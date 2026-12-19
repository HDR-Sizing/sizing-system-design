# Simulation study 2: Mixture of multivariate Student's t distributions

library(ks)
library(qrng)
library(dfoptim)
library(dplyr)

source("MixtureT_HDR.R")
source("SizingSystem_Core.R")

# Simulation settings
separation_values <- c(4)
cfg <- list(
  # Population distribution (component covariances, not scatter matrices)
  dimension = 3L, weights = c(.70, .30), dfs = c(8, 8),
  mu1 = c(0, 0, 0), mu2_reference = c(1, .5, .35),
  Sigma1 = 0.40 * matrix(c(1,.5,.7, .5,1,.3, .7,.3,1), 3, byrow = TRUE),
  Sigma2 = 0.40 * matrix(c(.6,-.25,.1, -.25,1.4,-.4, .1,-.4,.8), 3, byrow = TRUE),
  # HDR estimation
  hdr_probability = .95, bandwidth_adjust = .75, kde_padding = 4.5,
  kde_grid = c(101L, 101L, 101L),
  # Sizing system
  cube_side = 2, target_geometric_coverage = .99,
  K_min = 2L, K_max = 30L, stop_when_target_reached = TRUE,
  # HDR discretization
  discretization = "Sobol",  # or "RegularGrid"
  sobol_n_box = 2^15, regular_n_axis = 32L, n_replicates = 10L,
  # Optimization
  n_starts = 3L, n_candidates = 150L,
  hjk_maxfeval = 1000L, hjk_tol = 1/16, hjk_scale_multiplier = 4,
  # Training and evaluation samples
  n_train = 5000L, n_test = 100000L, n_volume = 100000L,
  seed = 20261113L
)

run_simulation <- function(separation, cfg) {
  cfg$separation <- separation
  out_dir <- file.path("results", paste0("sep_", gsub("\\.", "_", as.character(separation))))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(out_dir, "simulation_full.rds")
  if (file.exists(archive)) stop("Move or remove the existing archive before rerunning: ", archive)
  stopifnot(cfg$dimension == 3L, cfg$K_min >= 1, cfg$K_max >= cfg$K_min,
            cfg$n_candidates >= cfg$K_max, cfg$n_starts >= 1, cfg$n_replicates >= 1,
            all(cfg$cube_side > 0), length(cfg$cube_side) %in% c(1L, cfg$dimension),
            all(cfg$dfs > 2), cfg$hdr_probability > 0, cfg$hdr_probability < 1,
            cfg$target_geometric_coverage > 0, cfg$target_geometric_coverage <= 1)

  # A single independent population test sample per scenario.
  set.seed(cfg$seed + 999L)
  test <- r_t_mixture(cfg$n_test, cfg)
  results <- list(config = cfg, datasets = list(test = test), replicates = list(),
                  rng_kind = RNGkind(), session = sessionInfo())
  best_rows <- kstar_rows <- hdr_rows <- vector("list", cfg$n_replicates)

  for (r in seq_len(cfg$n_replicates)) {
    # 1. Estimate a new HDR for each training sample.
    set.seed(cfg$seed + 20000L * r)
    train <- r_t_mixture(cfg$n_train, cfg)
    hdr <- estimate_hdr(train, cfg)
    uniform <- r_uniform_estimated_hdr(cfg$n_volume, hdr, cfg$seed + 30000L * r)
    in_hdr_test <- inside_hdr(test, hdr)

    # 2. Independently randomized geometric discretization of the estimated HDR.
    disc <- make_discretization(hdr, cfg, r)
    P <- disc$points
    divisions <- if (cfg$discretization == "Sobol") cfg$sobol_n_box^(1/cfg$dimension) else cfg$regular_n_axis
    scale <- cfg$hjk_scale_multiplier * min((hdr$box$upper - hdr$box$lower) / divisions)
    eval_data <- list(test = test, uniform_HDR = uniform$points)
    solutions <- rows <- list()
    K_star <- NA_integer_

    for (K in seq.int(cfg$K_min, cfg$K_max)) {
      # 3. Optimize geometric coverage and select the best start on P only.
      starts <- lapply(seq_len(cfg$n_starts), function(s) {
        set.seed(cfg$seed + 100000L * r + 100L * K + s)
        greedy <- sizing_greedy(P, K, cfg$cube_side, cfg$n_candidates)
        opt <- sizing_hjk(P, greedy$centers, cfg$cube_side, scale, cfg)
        list(initial = greedy$centers, centers = opt$centers,
             greedy_n = opt$greedy_n, final_n = opt$final_n)
      })
      winner <- which.max(sapply(starts, function(x) x$final_n))
      centers <- starts[[winner]]$centers
      grid_coverage <- starts[[winner]]$final_n / nrow(P)
      if (is.na(K_star) && grid_coverage >= cfg$target_geometric_coverage) K_star <- K

      # 4. Evaluate the winning configuration, without influencing selection.
      met <- sizing_evaluate(P, centers, eval_data, in_hdr_test, cfg$cube_side)
      train_rate <- mean(sizing_covered(train, centers, cfg$cube_side))
      solutions[[as.character(K)]] <- list(starts = starts, best_start = winner,
                                           metrics = met, train_sample = train_rate)
      rows[[as.character(K)]] <- data.frame(
        replicate = r, K = K, best_start = winner, n_hdr = nrow(P),
        grid_coverage = met$discrete, volume_coverage = met$geometric,
        volume_mc_se = met$geometric_se, out_sample = met$out, train_sample = train_rate,
        out_cond_hdr = met$out_cond_hdr, out_cond_outside = met$out_cond_outside,
        fit_sum = met$fit_sum, fit_mean = met$fit_mean, fit_rms = met$fit_rms,
        fit_p90 = met$fit_p90, overlap_rate = met$overlap_rate,
        discretization_error_pp = 100 * (met$discrete - met$geometric),
        reached_target_grid = met$discrete >= cfg$target_geometric_coverage,
        reached_target_volume = met$geometric >= cfg$target_geometric_coverage)
      cat(sprintf("separation = %g | replicate = %d | K = %d | grid = %.2f%% | geometric = %.2f%%\n",
                  separation, r, K, 100 * met$discrete, 100 * met$geometric))
      if (cfg$stop_when_target_reached && !is.na(K_star)) break
    }

    results$replicates[[r]] <- list(train = train, hdr = hdr, uniform_HDR = uniform$points,
      uniform_diagnostics = uniform[names(uniform) != "points"], test_inside_hdr = in_hdr_test,
      discretization = P, discretization_diagnostics = disc[names(disc) != "points"],
      solutions = solutions, K_star = K_star)
    best_rows[[r]] <- bind_rows(rows)
    kstar_rows[[r]] <- data.frame(replicate = r, K_star = K_star,
                                  threshold_reached = !is.na(K_star), highest_K_evaluated = K)
    hdr_rows[[r]] <- data.frame(replicate = r, separation = separation,
      n_train = nrow(train), n_HDR_discretization = nrow(P), density_cutoff = hdr$cutoff,
      KDE_integrated_mass = hdr$grid_mass, KDE_HDR_integrated_mass = hdr$hdr_grid_mass,
      KDE_grid = paste(hdr$grid_size, collapse = "x"), bandwidth_det = det(hdr$H),
      HDR_probability_test = mean(in_hdr_test), HDR_box_volume = hdr$box_volume,
      HDR_volume_independent = uniform$volume_estimate)
    results$best_by_K <- bind_rows(best_rows)
    results$Kstar <- bind_rows(kstar_rows)
    results$HDR_by_replicate <- bind_rows(hdr_rows)
    saveRDS(results, archive)
    write.csv(results$best_by_K, file.path(out_dir, "best_by_K.csv"), row.names = FALSE)
    write.csv(results$Kstar, file.path(out_dir, "Kstar.csv"), row.names = FALSE)
    write.csv(results$HDR_by_replicate, file.path(out_dir, "HDR_by_replicate.csv"), row.names = FALSE)
  }
  invisible(results)
}

results <- lapply(separation_values, function(s) run_simulation(s, cfg))
names(results) <- separation_values
