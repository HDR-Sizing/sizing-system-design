# Geometric coverage, optimization and performance evaluation.
# All discretization points have equal weight.

sizing_covered <- function(P, centers, side) {
  P <- as.matrix(P)
  centers <- as.matrix(centers)
  half <- rep(side, length.out = ncol(P)) / 2
  hit <- rep(FALSE, nrow(P))
  for (k in seq_len(nrow(centers))) {
    one <- rep(TRUE, nrow(P))
    for (j in seq_len(ncol(P)))
      one <- one & (abs(P[, j] - centers[k, j]) <= half[j] + 1e-12)
    hit <- hit | one
  }
  hit
}

# Greedy initialization: maximize the number of newly covered points.
sizing_greedy <- function(P, K, side, n_candidates) {
  candidate_ids <- sample.int(nrow(P), min(nrow(P), n_candidates))
  candidates <- P[candidate_ids, , drop = FALSE]
  masks <- vapply(seq_len(nrow(candidates)), function(i)
    sizing_covered(P, candidates[i, , drop = FALSE], side), logical(nrow(P)))
  masks <- matrix(masks, nrow = nrow(P))
  selected <- integer(K)
  covered <- rep(FALSE, nrow(P))
  used <- rep(FALSE, ncol(masks))
  for (k in seq_len(K)) {
    gain <- colSums(masks[!covered, , drop = FALSE])
    gain[used] <- -Inf
    chosen <- which.max(gain)
    selected[k] <- chosen
    covered <- covered | masks[, chosen]
    used[chosen] <- TRUE
  }
  list(centers = candidates[selected, , drop = FALSE],
       n_covered = sum(covered))
}

# Refine the greedy solution by Hooke-Jeeves. Keep it if no improvement is found.
sizing_hjk <- function(P, initial, side, scale, cfg) {
  K <- nrow(initial)
  d <- ncol(initial)
  n_initial <- sum(sizing_covered(P, initial, side))
  objective <- function(z) {
    centers <- matrix(z * scale, nrow = K, ncol = d, byrow = TRUE)
    1 - mean(sizing_covered(P, centers, side))
  }
  fit <- dfoptim::hjk(as.vector(t(initial)) / scale, objective,
                      control = list(maxfeval = cfg$hjk_maxfeval,
                                     tol = cfg$hjk_tol, info = FALSE))
  proposed <- matrix(fit$par * scale, nrow = K, ncol = d, byrow = TRUE)
  colnames(proposed) <- colnames(initial)
  n_proposed <- sum(sizing_covered(P, proposed, side))
  improved <- n_proposed > n_initial
  list(centers = if (improved) proposed else initial,
       greedy_n = n_initial, final_n = max(n_initial, n_proposed))
}

# Assign each accommodated unit to its nearest compatible prototype.
# Ties are resolved by prototype order.
sizing_assign <- function(X, centers, side) {
  X <- as.matrix(X)
  centers <- as.matrix(centers)
  half <- rep(side, length.out = ncol(X)) / 2
  best_sq <- rep(Inf, nrow(X))
  assigned <- rep(NA_integer_, nrow(X))
  eligible_n <- integer(nrow(X))
  for (k in seq_len(nrow(centers))) {
    differences <- sweep(X, 2, centers[k, ], "-")
    eligible <- rep(TRUE, nrow(X))
    for (j in seq_len(ncol(X)))
      eligible <- eligible & (abs(differences[,j]) <= half[j] + 1e-12)
    eligible_n <- eligible_n + as.integer(eligible)
    sq <- rowSums(differences^2)
    better <- eligible & (sq < best_sq)
    assigned[better] <- k
    best_sq[better] <- sq[better]
  }
  distance <- sqrt(best_sq)
  distance[is.na(assigned)] <- NA_real_
  list(assigned = assigned, n_eligible = eligible_n,
       covered = !is.na(assigned), distance = distance)
}

sizing_fit_metrics <- function(X, centers, side) {
  res <- sizing_assign(X, centers, side)
  distances <- res$distance[res$covered]
  list(n = nrow(X), accommodated = sum(res$covered), rate = mean(res$covered),
       fit_sum = sum(distances),
       fit_mean = if (length(distances)) mean(distances) else NA_real_,
       fit_rms = if (length(distances)) sqrt(mean(distances^2)) else NA_real_,
       fit_p90 = if (length(distances)) unname(quantile(distances, .9)) else NA_real_,
       overlap_rate = mean(res$n_eligible > 1L))
}

# Independent evaluation after selecting prototype locations.
sizing_evaluate <- function(P, centers, datasets, in_hdr_test, side) {
  hit_hdr <- sizing_covered(datasets$uniform_HDR, centers, side)
  test <- sizing_fit_metrics(datasets$test, centers, side)
  hit_test <- sizing_covered(datasets$test, centers, side)
  p <- mean(hit_hdr)
  list(discrete = mean(sizing_covered(P, centers, side)),
       geometric = p, geometric_se = sqrt(p * (1 - p) / length(hit_hdr)),
       out = test$rate,
       out_cond_hdr = if (any(in_hdr_test)) mean(hit_test[in_hdr_test]) else NA_real_,
       out_cond_outside = if (any(!in_hdr_test)) mean(hit_test[!in_hdr_test]) else NA_real_,
       fit_sum = test$fit_sum, fit_mean = test$fit_mean,
       fit_rms = test$fit_rms, fit_p90 = test$fit_p90,
       overlap_rate = test$overlap_rate)
}
