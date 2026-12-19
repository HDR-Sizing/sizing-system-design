# Clivus: sizing system based on a four-dimensional Student t HDR.

library(qrng)
library(dfoptim)
library(dplyr)

source("StudentT_HDR.R")
source("SizingSystem_Core.R")

cfg <- list(
  input_file = "data/Clivus_16.csv",
  variables = c("INTERCLINOID_LENGHT", "INTERLACERUM_LENGHT",
                "INTERCONDYLAR_LENGHT", "INTRACRANIAL_CLIVUS_LENGHT"),
  input_to_mm = 10, seed = 20261116L,
  hdr_probability = .95, cube_side = rep(10, 4),
  target_geometric_coverage = .99, K_min = 10L, K_max = 25L,
  sobol_n_box = 2^15, n_replicates = 10L, n_starts = 3L, n_candidates = 150L,
  hjk_maxfeval = 1000L, hjk_tol = 1/16, hjk_scale_multiplier = 4,
  n_t_mc = 100000L, n_volume_mc = 100000L,
  t_fit_control = list(df_min = .25, df_max = 10000, em_tol = 1e-10,
                       em_maxit = 2000L, profile_tol = 1e-4)
)

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)
archive <- file.path(out_dir, "simulation_full.rds")
if (file.exists(archive)) stop("Move or remove the existing archive before rerunning: ", archive)

# The source measurements are in centimetres; all calculations use millimetres.
raw <- read.csv(cfg$input_file, check.names = FALSE, colClasses = "numeric")
X <- as.matrix(raw[, cfg$variables, drop = FALSE]) * cfg$input_to_mm
stopifnot(all(is.finite(X)),
          cfg$K_min >= 1L, cfg$K_min <= cfg$K_max, cfg$n_candidates >= cfg$K_max)

# The model, HDR and both Monte Carlo samples remain fixed across replicates.
hdr <- make_t_hdr(X, cfg$hdr_probability, cfg$t_fit_control)
datasets <- list(t_model = r_t_model(cfg$n_t_mc, hdr, cfg$seed + 1L),
                 uniform_HDR = r_uniform_t_hdr(cfg$n_volume_mc, hdr, cfg$seed + 2L))
flags <- list(observed = inside_t_hdr(X, hdr), model = inside_t_hdr(datasets$t_model, hdr))
cat(sprintf("Clivus: n = %d | df = %.4f | HDR volume = %.2f mm^4\n",
            nrow(X), hdr$df, hdr$exact_volume))

rate <- function(hit, mask) if (any(mask)) mean(hit[mask]) else NA_real_

# Independent geometric and model-based evaluation of the winning configuration.
evaluate_solution <- function(centers, coverage) {
  geometric <- mean(sizing_covered(datasets$uniform_HDR, centers, cfg$cube_side))
  hit_model <- sizing_covered(datasets$t_model, centers, cfg$cube_side)
  assigned <- sizing_assign(X, centers, cfg$cube_side)
  hit <- assigned$covered
  fit <- sizing_fit_metrics(X, centers, cfg$cube_side)
  list(grid_coverage = coverage, volume_coverage = geometric,
       volume_mc_se = sqrt(geometric * (1 - geometric) / nrow(datasets$uniform_HDR)),
       t_all = mean(hit_model), t_in_HDR = rate(hit_model, flags$model),
       t_outside_HDR = rate(hit_model, !flags$model),
       observed_all = mean(hit), observed_in_HDR = rate(hit, flags$observed),
       observed_outside_HDR = rate(hit, !flags$observed),
       observed_n = length(hit), observed_covered = sum(hit),
       observed_in_n = sum(flags$observed), observed_in_covered = sum(hit & flags$observed),
       observed_out_n = sum(!flags$observed), observed_out_covered = sum(hit & !flags$observed),
       fit_sum = fit$fit_sum, fit_mean = fit$fit_mean, fit_rms = fit$fit_rms,
       fit_p90 = fit$fit_p90, overlap_rate = fit$overlap_rate)
}

results <- list(config = cfg, hdr = hdr, data = X, datasets = datasets, flags = flags,
                replicates = list(), input_md5 = tools::md5sum(cfg$input_file),
                rng_kind = RNGkind(), session = sessionInfo())
best_rows <- kstar_rows <- hdr_rows <- vector("list", cfg$n_replicates)
scale <- cfg$hjk_scale_multiplier * min((hdr$box$upper - hdr$box$lower) / cfg$sobol_n_box^(1/hdr$d))

for (r in seq_len(cfg$n_replicates)) {
  disc <- make_discretization(hdr, cfg, r)
  P <- disc$points
  if (nrow(P) < cfg$K_max) stop("Too few discretization points.")
  solutions <- rows <- list()
  K_star <- NA_integer_

  for (K in seq.int(cfg$K_min, cfg$K_max)) {
    # Each start uses only the geometric discretization for optimization.
    starts <- lapply(seq_len(cfg$n_starts), function(s) {
      seed <- cfg$seed + 100000L * r + 100L * K + s
      set.seed(seed)
      t0 <- proc.time()[["elapsed"]]
      greedy <- sizing_greedy(P, K, cfg$cube_side, cfg$n_candidates)
      seconds_greedy <- proc.time()[["elapsed"]] - t0
      t0 <- proc.time()[["elapsed"]]
      opt <- sizing_hjk(P, greedy$centers, cfg$cube_side, scale, cfg)
      list(seed = seed, initial = greedy$centers, centers = opt$centers,
           greedy_n = opt$greedy_n, final_n = opt$final_n,
           seconds_greedy = seconds_greedy, seconds_hjk = proc.time()[["elapsed"]] - t0)
    })
    winner <- which.max(sapply(starts, function(z) z$final_n))
    coverage <- starts[[winner]]$final_n / nrow(P)
    if (coverage >= cfg$target_geometric_coverage) K_star <- K

    t0 <- proc.time()[["elapsed"]]
    met <- evaluate_solution(starts[[winner]]$centers, coverage)
    seconds_evaluation <- proc.time()[["elapsed"]] - t0
    solutions[[as.character(K)]] <- list(starts = starts, best_start = winner,
                                          metrics = met, seconds_evaluation = seconds_evaluation)
    rows[[as.character(K)]] <- data.frame(
      replicate = r, K = K, best_start = winner, n_hdr = nrow(P),
      greedy_coverage = starts[[winner]]$greedy_n / nrow(P), as.data.frame(met),
      discretization_error_pp = 100 * (met$grid_coverage - met$volume_coverage),
      reached_target_grid = met$grid_coverage >= cfg$target_geometric_coverage,
      reached_target_volume = met$volume_coverage >= cfg$target_geometric_coverage)
    cat(sprintf("Replicate %d | K = %d | Sobol = %.2f%% | geometric = %.2f%%\n",
                r, K, 100 * coverage, 100 * met$volume_coverage))
    if (!is.na(K_star)) break
  }

  results$replicates[[r]] <- list(discretization = P, discretization_seed = disc$seed,
                                 solutions = solutions, K_star = K_star)
  best_rows[[r]] <- bind_rows(rows)
  kstar_rows[[r]] <- data.frame(replicate = r, K_star = K_star,
                                threshold_reached = !is.na(K_star), highest_K_evaluated = K)
  volume <- hdr$box_volume * nrow(P) / disc$n_generated
  hdr_rows[[r]] <- data.frame(replicate = r, n_generated = disc$n_generated, n_hdr = nrow(P),
                             HDR_volume = hdr$exact_volume, discretization_volume = volume,
                             volume_error_pct = 100 * (volume / hdr$exact_volume - 1))
  results$best_by_K <- bind_rows(best_rows)
  results$Kstar <- bind_rows(kstar_rows)
  results$HDR_by_replicate <- bind_rows(hdr_rows)
  saveRDS(results, archive)
  write.csv(results$best_by_K, file.path(out_dir, "best_by_K.csv"), row.names = FALSE)
  write.csv(results$Kstar, file.path(out_dir, "Kstar.csv"), row.names = FALSE)
  write.csv(results$HDR_by_replicate, file.path(out_dir, "HDR_by_replicate.csv"), row.names = FALSE)
}
print(results$Kstar, row.names = FALSE)
