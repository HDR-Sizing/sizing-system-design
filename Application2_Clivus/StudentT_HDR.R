# Multivariate Student t likelihood, HDR, sampling and Sobol discretization.
# S is the scale matrix; for nu > 2, covariance = nu*S/(nu-2).

t_loglik <- function(X, mu, S, nu) {
  R <- chol(S)
  D2 <- stats::mahalanobis(X, mu, S)
  n <- nrow(X); d <- ncol(X)
  if (is.infinite(nu))
    return(-n * (d * log(2*pi)/2 + sum(log(diag(R)))) - sum(D2)/2)
  constant <- lgamma((nu+d)/2) - lgamma(nu/2) - d*log(nu*pi)/2
  n * (constant - sum(log(diag(R)))) - (nu+d)/2 * sum(log1p(D2/nu))
}

# Conditional maximum likelihood at fixed degrees of freedom.
t_fit_fixed <- function(X, nu, control) {
  if (is.infinite(nu)) {
    mu <- colMeans(X)
    S <- cov(X) * (nrow(X)-1)/nrow(X)  # Gaussian MLE
    return(list(mu = mu, scale = S, df = Inf,
                logLik = t_loglik(X, mu, S, Inf), iterations = 0L))
  }
  z <- MASS::cov.trob(X, nu = nu, maxit = control$em_maxit, tol = control$em_tol)
  list(mu = z$center, scale = z$cov, df = nu,
       logLik = t_loglik(X, z$center, z$cov, nu), iterations = z$iter)
}

# Profile over log(nu); include nu=Inf explicitly to represent the Gaussian limit.
# Whitening improves conditioning and makes the algorithm affine equivariant.
t_fit <- function(X, control) {
  X <- as.matrix(X)
  n <- nrow(X); d <- ncol(X)
  if (n <= d+2L || any(!is.finite(X))) stop("Insufficient or non-finite data.")
  offset <- colMeans(X)
  R <- chol(stats::cov(X) * (n-1)/n)
  Y <- sweep(X, 2L, offset, "-") %*% backsolve(R, diag(d))
  cache <- new.env(parent = emptyenv())
  evaluate <- function(log_nu) {
    key <- sprintf("%.14g", log_nu)
    if (!exists(key, envir = cache, inherits = FALSE)) {
      nu <- if (is.infinite(log_nu)) Inf else exp(log_nu)
      assign(key, t_fit_fixed(Y, nu, control), envir = cache)
    }
    get(key, envir = cache, inherits = FALSE)
  }
  grid <- sort(unique(c(log(control$df_min), log(control$df_max),
    log(c(0.5, 1, 2, 4, 8, 16, 32, 64, 128, 512)))))
  grid <- grid[grid >= log(control$df_min) & grid <= log(control$df_max)]
  likelihood <- vapply(grid, function(z) evaluate(z)$logLik, numeric(1))
  # Refine every grid-local maximum, including maxima adjacent to a boundary.
  peaks <- which(likelihood >= c(-Inf, head(likelihood, -1L)) &
                 likelihood >= c(tail(likelihood, -1L), -Inf))
  for (k in peaks) {
    interval <- grid[c(max(1L, k-1L), min(length(grid), k+1L))]
    opt <- stats::optimize(function(z) evaluate(z)$logLik, interval = interval,
                           maximum = TRUE, tol = control$profile_tol)
    evaluate(opt$maximum)
  }
  normal <- evaluate(Inf)
  candidates <- as.list(cache)
  best <- candidates[[which.max(vapply(candidates, function(z) z$logLik, numeric(1)))]]
  # Prefer the exact Gaussian limit when likelihood differences are numerical noise.
  if (best$logLik-normal$logLik <= 1e-7) best <- normal
  profile <- do.call(rbind, lapply(candidates, function(z)
    data.frame(df = z$df, logLik = z$logLik-n*sum(log(diag(R))))))
  best$mu <- as.numeric(offset + best$mu %*% R)
  names(best$mu) <- colnames(X)
  best$scale <- t(R) %*% best$scale %*% R
  dimnames(best$scale) <- list(colnames(X), colnames(X))
  best$logLik <- best$logLik - n*sum(log(diag(R)))
  best$covariance <- if (best$df > 2) best$scale *
    (if (is.infinite(best$df)) 1 else best$df/(best$df-2)) else NULL
  best$boundary <- if (is.infinite(best$df)) "Gaussian limit" else
    if (best$df <= control$df_min*(1+1e-3)) "lower df bound" else
    if (best$df >= control$df_max*(1-1e-3)) "upper finite df bound" else "interior"
  best$profile <- profile[order(profile$df), ]
  best
}

t_radial_cdf <- function(D2, d, nu) {
  if (is.infinite(nu)) stats::pchisq(D2, df = d) else stats::pf(D2/d, d, nu)
}
t_radial_quantile <- function(p, d, nu) {
  if (is.infinite(nu)) stats::qchisq(p, df = d) else d*stats::qf(p, d, nu)
}
t_random_standard <- function(n, d, nu) {
  Z <- matrix(stats::rnorm(n*d), n, d)
  # ONE mixing chi-square per row, shared by all coordinates (elliptical t).
  if (is.finite(nu)) Z <- Z/sqrt(stats::rchisq(n, nu)/nu)
  Z
}

make_t_hdr <- function(X, probability, control) {
  X <- as.matrix(X)
  d <- ncol(X)
  fit <- t_fit(X, control)
  mu <- fit$mu
  S <- fit$scale
  L <- t(chol(S))
  q <- t_radial_quantile(probability, d, fit$df)
  extents <- sqrt(q * diag(S))
  box <- list(lower = mu-extents, upper = mu+extents)
  volume <- exp(d*log(pi)/2 + d*log(q)/2 + sum(log(diag(L))) - lgamma(d/2+1))
  list(type = "fitted_multivariate_t", probability = probability, d = d,
       mu = mu, scale = S, covariance = fit$covariance, df = fit$df, fit = fit, L = L,
       q = q, box = box, box_volume = prod(box$upper-box$lower), exact_volume = volume)
}
inside_t_hdr <- function(X, hdr) {
  as.numeric(stats::mahalanobis(as.matrix(X), hdr$mu, hdr$scale)) <= hdr$q + 1e-10
}
r_t_model <- function(n, hdr, seed) {
  set.seed(seed)
  # ONE mixing chi-square per row; independent rt() coordinates would give
  # a different joint distribution from an elliptical multivariate t.
  Z <- t_random_standard(n, hdr$d, hdr$df)
  X <- sweep(Z %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- names(hdr$mu)
  X
}
r_uniform_t_hdr <- function(n, hdr, seed) {
  # Uniform VOLUME in the fitted ellipsoid, without t-density weighting.
  set.seed(seed)
  Z <- matrix(stats::rnorm(n*hdr$d), ncol = hdr$d)
  Z <- sweep(Z, 1, sqrt(rowSums(Z^2)), "/")
  Z <- Z * stats::runif(n)^(1/hdr$d)
  X <- sweep((sqrt(hdr$q)*Z) %*% t(hdr$L), 2, hdr$mu, "+")
  colnames(X) <- names(hdr$mu)
  X
}

make_discretization <- function(hdr, cfg, replicate) {
  seed <- cfg$seed + 1000L * replicate
  U <- qrng::sobol(cfg$sobol_n_box, d = hdr$d, randomize = "digital.shift", seed = seed)
  X <- sweep(sweep(U, 2, hdr$box$upper - hdr$box$lower, "*"), 2, hdr$box$lower, "+")
  P <- X[inside_t_hdr(X, hdr), , drop = FALSE]
  colnames(P) <- names(hdr$mu)
  list(points = P, seed = seed, n_generated = nrow(X))
}
