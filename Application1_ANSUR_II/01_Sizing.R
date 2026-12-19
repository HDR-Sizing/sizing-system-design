# ANSUR II: Gaussian HDR and geometric sizing of male pants.

library(qrng)
library(dfoptim)
library(dplyr)

source("Gaussian_HDR.R")
source("SizingSystem_Core.R")

cfg <- list(
  input_file = "data/ANSUR_II_MALE_Public.csv",
  data_url = "https://tools.openlab.psu.edu/publicData/ANSUR_II_MALE_Public.csv",
  variables = c("waistcircumference", "crotchheight"),
  seed = 20261116L, split_seed = 20261125L, n_train = 2857L,
  hdr_probability = .95, cube_side = c(76.2, 50.8),
  target_geometric_coverage = .99, K_min = 20L, K_max = 45L, benchmark_K = 38L,
  sobol_n_box = 2^15, n_replicates = 5L, n_starts = 3L, n_candidates = 150L,
  hjk_maxfeval = 1000L, hjk_tol = 1/16, hjk_scale_multiplier = 4,
  n_gaussian_mc = 100000L, n_volume_mc = 100000L
)

out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)
archive <- file.path(out_dir, "simulation_full.rds")
if (file.exists(archive)) stop("Move or remove the existing archive before rerunning: ", archive)

# Download the original ANSUR II male database only if it is not available locally.
if (!file.exists(cfg$input_file)) {
  dir.create(dirname(cfg$input_file), recursive = TRUE, showWarnings = FALSE)
  download.file(cfg$data_url, cfg$input_file, mode = "wb")
}
if (unname(tools::md5sum(cfg$input_file)) != "97c30e4c9b67b57d2af186828b574f53")
  warning("The input CSV differs from the original ANSUR II file; verify its contents and row order.")

# Fixed training/test split. The original CSV measurements are already in mm.
raw <- read.csv(cfg$input_file, check.names = FALSE, fileEncoding = "latin1")
X <- as.matrix(raw[, cfg$variables, drop = FALSE])
storage.mode(X) <- "double"
ids <- trimws(as.character(raw$subjectid))
stopifnot(all(is.finite(X)), !anyNA(ids), !anyDuplicated(ids), all(nzchar(ids)),
          cfg$n_train > 2L, cfg$n_train < nrow(X),
          cfg$K_min >= 1L, cfg$K_min <= cfg$benchmark_K,
          cfg$benchmark_K <= cfg$K_max, cfg$n_candidates >= cfg$K_max,
          cfg$n_replicates >= 1L, cfg$n_starts >= 1L, all(cfg$cube_side > 0))
set.seed(cfg$split_seed)
train_rows <- sort(sample.int(nrow(X), cfg$n_train))
test_rows <- setdiff(seq_len(nrow(X)), train_rows)
train <- list(X = X[train_rows, , drop = FALSE], ids = ids[train_rows], rows = train_rows)
test <- list(X = X[test_rows, , drop = FALSE], ids = ids[test_rows], rows = test_rows)

# The same fitted HDR and independent evaluation samples are used in every replicate.
hdr <- fit_gaussian_hdr(train$X, cfg$hdr_probability)
datasets <- list(gaussian_model = r_gaussian_model(cfg$n_gaussian_mc, hdr, cfg$seed + 1L),
                 uniform_HDR = r_uniform_gaussian_hdr(cfg$n_volume_mc, hdr, cfg$seed + 2L),
                 test = test$X)
flags <- list(train = inside_gaussian_hdr(train$X, hdr),
              test = inside_gaussian_hdr(test$X, hdr),
              model = inside_gaussian_hdr(datasets$gaussian_model, hdr))
cat(sprintf("Training n = %d | test n = %d | HDR area = %.1f mm^2\n",
            nrow(train$X), nrow(test$X), hdr$exact_volume))

# Accommodation conditional on HDR membership, including counts for the observed data.
evaluate_observed <- function(X, in_hdr, centers, side) {
  hit <- sizing_covered(X, centers, side)
  fit <- sizing_fit_metrics(X, centers, side)
  list(all = mean(hit), in_HDR = if (any(in_hdr)) mean(hit[in_hdr]) else NA_real_,
       outside_HDR = if (any(!in_hdr)) mean(hit[!in_hdr]) else NA_real_,
       n = length(hit), covered = sum(hit), in_n = sum(in_hdr),
       in_covered = sum(hit & in_hdr), out_n = sum(!in_hdr),
       out_covered = sum(hit & !in_hdr), fit_sum = fit$fit_sum,
       fit_mean = fit$fit_mean, fit_rms = fit$fit_rms, fit_p90 = fit$fit_p90,
       overlap_rate = fit$overlap_rate)
}

# Independent evaluation of the winning configuration only.
evaluate_solution <- function(centers, coverage) {
  geometric <- mean(sizing_covered(datasets$uniform_HDR, centers, cfg$cube_side))
  observed <- evaluate_observed(train$X, flags$train, centers, cfg$cube_side)
  heldout <- evaluate_observed(test$X, flags$test, centers, cfg$cube_side)
  hit <- sizing_covered(datasets$gaussian_model, centers, cfg$cube_side)
  list(grid_coverage = coverage, volume_coverage = geometric,
       volume_mc_se = sqrt(geometric * (1 - geometric) / nrow(datasets$uniform_HDR)),
       gaussian_all = mean(hit),
       gaussian_in_HDR = if (any(flags$model)) mean(hit[flags$model]) else NA_real_,
       gaussian_outside_HDR = if (any(!flags$model)) mean(hit[!flags$model]) else NA_real_,
       observed_all = observed$all, observed_in_HDR = observed$in_HDR,
       observed_outside_HDR = observed$outside_HDR, observed_n = observed$n,
       observed_covered = observed$covered, observed_in_n = observed$in_n,
       observed_in_covered = observed$in_covered, observed_out_n = observed$out_n,
       observed_out_covered = observed$out_covered, fit_sum = observed$fit_sum,
       fit_mean = observed$fit_mean, fit_rms = observed$fit_rms,
       fit_p90 = observed$fit_p90, overlap_rate = observed$overlap_rate,
       ANSUR_II_test_n = heldout$n, ANSUR_II_test_covered = heldout$covered,
       ANSUR_II_test_all = heldout$all, ANSUR_II_test_in_HDR = heldout$in_HDR,
       ANSUR_II_test_outside_HDR = heldout$outside_HDR,
       ANSUR_II_test_in_n = heldout$in_n, ANSUR_II_test_in_covered = heldout$in_covered,
       ANSUR_II_test_out_n = heldout$out_n, ANSUR_II_test_out_covered = heldout$out_covered,
       ANSUR_II_test_fit_sum = heldout$fit_sum, ANSUR_II_test_fit_mean = heldout$fit_mean,
       ANSUR_II_test_fit_rms = heldout$fit_rms, ANSUR_II_test_fit_p90 = heldout$fit_p90,
       ANSUR_II_test_overlap_rate = heldout$overlap_rate,
       full_all = (observed$covered + heldout$covered) / (observed$n + heldout$n))
}

results <- list(config = cfg, hdr = hdr, train = train, test = test,
                datasets = datasets, flags = flags, replicates = list(),
                input_md5 = tools::md5sum(cfg$input_file),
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
    # Select the best start using only the geometric discretization.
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
    if (is.na(K_star) && coverage >= cfg$target_geometric_coverage) K_star <- K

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
    if (!is.na(K_star) && K >= cfg$benchmark_K) break
  }

  results$replicates[[r]] <- list(discretization = P, discretization_seed = disc$seed,
                                  solutions = solutions, K_star = K_star)
  best_rows[[r]] <- bind_rows(rows)
  kstar_rows[[r]] <- data.frame(replicate = r, K_star = K_star,
                                threshold_reached = !is.na(K_star), highest_K_evaluated = K)
  area <- hdr$box_volume * nrow(P) / disc$n_generated
  hdr_rows[[r]] <- data.frame(replicate = r, n_generated = disc$n_generated, n_hdr = nrow(P),
                             HDR_area = hdr$exact_volume, discretization_area = area,
                             area_error_pct = 100 * (area / hdr$exact_volume - 1))
  results$best_by_K <- bind_rows(best_rows)
  results$Kstar <- bind_rows(kstar_rows)
  results$HDR_by_replicate <- bind_rows(hdr_rows)
  saveRDS(results, archive)
  write.csv(results$best_by_K, file.path(out_dir, "best_by_K.csv"), row.names = FALSE)
  write.csv(results$Kstar, file.path(out_dir, "Kstar.csv"), row.names = FALSE)
  write.csv(results$HDR_by_replicate, file.path(out_dir, "HDR_by_replicate.csv"), row.names = FALSE)
}
print(results$Kstar, row.names = FALSE)
