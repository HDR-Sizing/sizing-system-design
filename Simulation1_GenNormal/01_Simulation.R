# Simulation study 1: Multivariate p-generalized normal distributions

library(qrng)
library(dfoptim)
library(dplyr)

source("GenNormal_HDR.R")
source("SizingSystem_Core.R")

# Simulation settings
p_values <- c(0.75, 1, 2, 4)
cfg <- list(
  # Population distribution
  mu = c(0, 0, 0),
  Sigma = matrix(c(1, .5, .7, .5, 1, .3, .7, .3, 1), 3, byrow = TRUE),
  # Sizing system
  gamma = 0.95, tau = 0.99, side = 2,
  K_min = 2L, K_max = 30L, stop_when_target_reached = TRUE,
  # Discretization
  discretization = "Sobol",  # or "RegularGrid"
  n_sobol = 2^15, regular_n_axis = 32L, n_replicates = 10L,
  # Optimization
  n_starts = 3L, n_candidates = 150L,
  hjk_maxfeval = 1000L, hjk_tol = 1/16, hjk_scale_multiplier = 4,
  # Descriptive and evaluation samples
  n_train = 3000L, n_test = 100000L, n_volume = 100000L,
  seed = 20261101L
)

# One scenario, with fixed evaluation samples across replicates.
run_simulation <- function(p, cfg) {
  cfg$p <- p
  out_dir <- file.path("results", paste0("p", p))
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  archive <- file.path(out_dir, "simulation_full.rds")
  if (file.exists(archive)) stop("Move or remove the existing archive before rerunning: ", archive)
  stopifnot(cfg$K_min >= 1, cfg$K_max >= cfg$K_min,
            cfg$n_candidates >= cfg$K_max, cfg$n_starts >= 1,
            cfg$n_replicates >= 1, all(cfg$side > 0),
            length(cfg$side) %in% c(1L, length(cfg$mu)))

  # 1. Analytic HDR and independent samples
  hdr <- make_hdr(cfg)
  datasets <- list(train = r_dgp(cfg$n_train, hdr, cfg$seed + 1L),
                   test = r_dgp(cfg$n_test, hdr, cfg$seed + 2L),
                   uniform_HDR = r_uniform_hdr(cfg$n_volume, hdr, cfg$seed + 3L))
  in_hdr_test <- inside_hdr(datasets$test, hdr)
  stopifnot(all(inside_hdr(datasets$uniform_HDR, hdr)))
  divisions <- if (cfg$discretization == "Sobol") cfg$n_sobol^(1/hdr$d) else cfg$regular_n_axis
  scale <- cfg$hjk_scale_multiplier * min((hdr$box$upper - hdr$box$lower) / divisions)

  results <- list(config = cfg, hdr = hdr, datasets = datasets,
                  test_inside_hdr = in_hdr_test, replicates = list(),
                  rng_kind = RNGkind(), session = sessionInfo())
  best_rows <- kstar_rows <- vector("list", cfg$n_replicates)

  for (r in seq_len(cfg$n_replicates)) {
    # 2. Independently randomized HDR discretization
    P <- make_discretization(hdr, cfg, r)
    solutions <- rows <- list()
    K_star <- NA_integer_

    for (K in seq.int(cfg$K_min, cfg$K_max)) {
      # 3. Geometric optimization: select the best of three starts on P only.
      starts <- lapply(seq_len(cfg$n_starts), function(s) {
        set.seed(cfg$seed + 100000L * r + 100L * K + s)
        greedy <- sizing_greedy(P, K, cfg$side, cfg$n_candidates)
        opt <- sizing_hjk(P, greedy$centers, cfg$side, scale, cfg)
        list(initial = greedy$centers, centers = opt$centers,
             greedy_n = opt$greedy_n, final_n = opt$final_n)
      })
      winner <- which.max(sapply(starts, function(x) x$final_n))
      centers <- starts[[winner]]$centers
      grid_coverage <- starts[[winner]]$final_n / nrow(P)
      if (is.na(K_star) && grid_coverage >= cfg$tau) K_star <- K

      # 4. Independent evaluation of the selected configuration
      met <- sizing_evaluate(P, centers, datasets, in_hdr_test, cfg$side)
      solutions[[as.character(K)]] <- list(starts = starts, best_start = winner, metrics = met)
      rows[[as.character(K)]] <- data.frame(
        replicate = r, K = K, best_start = winner, n_hdr = nrow(P),
        grid_coverage = met$discrete, volume_coverage = met$geometric,
        volume_mc_se = met$geometric_se, out_sample = met$out,
        out_cond_hdr = met$out_cond_hdr, out_cond_outside = met$out_cond_outside,
        fit_sum = met$fit_sum, fit_mean = met$fit_mean, fit_rms = met$fit_rms,
        fit_p90 = met$fit_p90, overlap_rate = met$overlap_rate,
        discretization_error_pp = 100 * (met$discrete - met$geometric),
        reached_target_grid = met$discrete >= cfg$tau,
        reached_target_volume = met$geometric >= cfg$tau)
      cat(sprintf("p = %g | replicate = %d | K = %d | grid = %.2f%% | geometric = %.2f%%\n",
                  p, r, K, 100 * met$discrete, 100 * met$geometric))
      if (cfg$stop_when_target_reached && !is.na(K_star)) break
    }

    results$replicates[[r]] <- list(discretization = P, solutions = solutions, K_star = K_star)
    best_rows[[r]] <- bind_rows(rows)
    kstar_rows[[r]] <- data.frame(replicate = r, K_star = K_star,
                                  threshold_reached = !is.na(K_star), highest_K_evaluated = K)
    results$best_by_K <- bind_rows(best_rows)
    results$Kstar <- bind_rows(kstar_rows)
    saveRDS(results, archive)
    write.csv(results$best_by_K, file.path(out_dir, "best_by_K.csv"), row.names = FALSE)
    write.csv(results$Kstar, file.path(out_dir, "Kstar.csv"), row.names = FALSE)
  }
  invisible(results)
}

results <- lapply(p_values, function(p) run_simulation(p, cfg))
names(results) <- p_values
