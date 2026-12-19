# Construction, sampling and discretization of a fitted Gaussian HDR.

fit_gaussian_hdr <- function(X, probability) {
  d <- ncol(X)
  mu <- colMeans(X)
  Sigma <- cov(X)
  q <- qchisq(probability, df = d)
  extents <- sqrt(q * diag(Sigma))
  box <- list(lower = mu - extents, upper = mu + extents)
  list(type = "fitted_gaussian", probability = probability, d = d,
       mu = mu, Sigma = Sigma, L = t(chol(Sigma)), q = q, box = box,
       box_volume = prod(box$upper - box$lower),
       exact_volume = pi^(d/2) * q^(d/2) * sqrt(det(Sigma)) / gamma(d/2 + 1))
}

inside_gaussian_hdr <- function(X, hdr) {
  Y <- sweep(as.matrix(X), 2, hdr$mu, "-")
  rowSums((Y %*% solve(hdr$Sigma)) * Y) <= hdr$q + 1e-10
}

r_gaussian_model <- function(n, hdr, seed) {
  set.seed(seed)
  Z <- matrix(rnorm(n * hdr$d), ncol = hdr$d)
  X <- sweep(Z %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- names(hdr$mu)
  X
}

r_uniform_gaussian_hdr <- function(n, hdr, seed) {
  set.seed(seed)
  Z <- matrix(rnorm(n * hdr$d), ncol = hdr$d)
  Z <- sweep(Z, 1, sqrt(rowSums(Z^2)), "/")
  Z <- Z * runif(n)^(1/hdr$d)
  X <- sweep((sqrt(hdr$q) * Z) %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- names(hdr$mu)
  X
}

make_discretization <- function(hdr, cfg, replicate) {
  seed <- cfg$seed + 1000L * replicate
  U <- qrng::sobol(cfg$sobol_n_box, d = hdr$d, randomize = "digital.shift", seed = seed)
  X <- sweep(sweep(U, 2, hdr$box$upper - hdr$box$lower, "*"), 2, hdr$box$lower, "+")
  P <- X[inside_gaussian_hdr(X, hdr), , drop = FALSE]
  colnames(P) <- names(hdr$mu)
  list(points = P, seed = seed, n_generated = nrow(X))
}

# Boundary of a bivariate Gaussian HDR.
gaussian_hdr_boundary <- function(hdr, n = 361L) {
  angle <- seq(0, 2 * pi, length.out = n)
  E <- sweep(sqrt(hdr$q) * cbind(cos(angle), sin(angle)) %*% t(hdr$L), 2, hdr$mu, "+")
  data.frame(x = E[, 1], y = E[, 2])
}
