# Multivariate p-generalized normal distribution and analytic HDR.

gg_scale <- function(p) exp((lgamma(1 / p) - lgamma(3 / p)) / 2)

make_hdr <- function(cfg) {
  d <- length(cfg$mu)
  stopifnot(cfg$p > 0, cfg$gamma > 0, cfg$gamma < 1,
            isSymmetric(cfg$Sigma), all(dim(cfg$Sigma) == c(d, d)))
  L <- t(chol(cfg$Sigma))
  cutoff <- qgamma(cfg$gamma, shape = d / cfg$p, rate = 1)
  radius <- gg_scale(cfg$p) * cutoff^(1 / cfg$p)
  # Exact bounding box of the transformed Lp region.
  if (cfg$p <= 1) {
    extents <- radius * apply(abs(L), 1L, max)
  } else {
    dual <- cfg$p / (cfg$p - 1)
    extents <- radius * (rowSums(abs(L)^dual))^(1 / dual)
  }
  log_vol <- log(abs(det(L))) + d * log(2) + d * lgamma(1 + 1/cfg$p) -
    lgamma(1 + d/cfg$p) + d * log(radius)
  box <- list(lower = cfg$mu - extents, upper = cfg$mu + extents)
  list(p = cfg$p, d = d,
       mu = cfg$mu, Sigma = cfg$Sigma, L = L,
       probability = cfg$gamma, cutoff = cutoff, radius = radius,
       box = box, box_volume = prod(box$upper - box$lower),
       exact_volume = exp(log_vol))
}

inside_hdr <- function(X, hdr) {
  X <- as.matrix(X)
  Z <- t(solve(hdr$L, t(sweep(X, 2, hdr$mu, "-"))))
  rowSums((abs(Z) / gg_scale(hdr$p))^hdr$p) <= hdr$cutoff + 1e-10
}

r_dgp <- function(n, hdr, seed) {
  set.seed(seed)
  G <- matrix(rgamma(n * hdr$d, shape = 1 / hdr$p), ncol = hdr$d)
  S <- matrix(sample(c(-1, 1), n * hdr$d, replace = TRUE), ncol = hdr$d)
  Z <- gg_scale(hdr$p) * S * G^(1 / hdr$p)
  X <- sweep(Z %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- paste0("X", seq_len(hdr$d))
  X
}

# Uniform sampling by gamma angular coordinates and radial factor U^(1/d).
r_uniform_hdr <- function(n, hdr, seed) {
  set.seed(seed)
  G <- matrix(rgamma(n * hdr$d, shape = 1 / hdr$p), ncol = hdr$d)
  W <- sweep(G, 1, rowSums(G), "/")^(1 / hdr$p)
  S <- matrix(sample(c(-1, 1), n * hdr$d, replace = TRUE), ncol = hdr$d)
  radius <- hdr$radius * runif(n)^(1 / hdr$d)
  Z <- sweep(S * W, 1, radius, "*")
  X <- sweep(Z %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- paste0("X", seq_len(hdr$d))
  X
}

# Randomized discretization within the bounding box, restricted to the HDR.
make_discretization <- function(hdr, cfg, replicate) {
  seed <- cfg$seed + 1000L * replicate
  if (cfg$discretization == "Sobol") {
    U <- qrng::sobol(cfg$n_sobol, d = hdr$d, randomize = "digital.shift", seed = seed)
  } else if (cfg$discretization == "RegularGrid") {
    set.seed(seed)
    phase <- runif(hdr$d)
    axis <- lapply(seq_len(hdr$d), function(j)
      (seq_len(cfg$regular_n_axis) - 1 + phase[j]) / cfg$regular_n_axis)
    U <- as.matrix(expand.grid(axis, KEEP.OUT.ATTRS = FALSE))
  } else {
    stop("Unknown discretization: ", cfg$discretization)
  }
  X <- sweep(sweep(U, 2, hdr$box$upper - hdr$box$lower, "*"), 2, hdr$box$lower, "+")
  P <- X[inside_hdr(X, hdr), , drop = FALSE]
  colnames(P) <- paste0("X", seq_len(hdr$d))
  if (nrow(P) < cfg$n_candidates) stop("Too few HDR discretization points.")
  P
}
