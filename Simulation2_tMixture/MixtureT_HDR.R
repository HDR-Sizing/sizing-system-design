# Population generation, KDE-based HDR construction and discretization.

# Sigma1/Sigma2 denote COMPONENT COVARIANCES, not t scatter matrices.
r_t_mixture <- function(n, cfg) {
  d <- cfg$dimension
  labels <- sample.int(2L, n, replace = TRUE, prob = cfg$weights)
  X <- matrix(NA_real_, n, d)
  means <- list(cfg$mu1, cfg$mu1 + cfg$separation * (cfg$mu2_reference - cfg$mu1))
  covs <- list(cfg$Sigma1, cfg$Sigma2)
  for (k in 1:2) {
    ids <- which(labels == k)
    nk <- length(ids)
    if (!nk) next
    scatter <- covs[[k]] * (cfg$dfs[k] - 2) / cfg$dfs[k]
    L <- t(chol(scatter))
    Z <- matrix(rnorm(nk*d), nk, d) %*% t(L)
    scales <- sqrt(rchisq(nk, df = cfg$dfs[k]) / cfg$dfs[k])
    X[ids, ] <- sweep(sweep(Z, 1, scales, "/"), 2, means[[k]], "+")
  }
  colnames(X) <- paste0("X", seq_len(d))
  X
}

# KDE and HDR cutoff by trapezoidal integration of the density grid.

estimate_hdr <- function(X, cfg) {
  d <- ncol(X)
  H <- cfg$bandwidth_adjust^2 * nrow(X)^(-2 / (d + 4)) * stats::cov(X)
  chol(H)
  kernel_sd <- sqrt(diag(H))
  lower <- apply(X, 2, min) - cfg$kde_padding * kernel_sd
  upper <- apply(X, 2, max) + cfg$kde_padding * kernel_sd
  grid_size <- as.integer(cfg$kde_grid)

  # Estimate KDE on a regular grid; refine the grid if integration is inaccurate.
  for (attempt in 1:3) {
    fit <- ks::kde(x = X, H = H, binned = FALSE, gridsize = grid_size,
                   xmin = lower, xmax = upper, supp = cfg$kde_padding,
                   compute.cont = FALSE, density = TRUE)
    axes <- fit$eval.points
    D <- fit$estimate
    if (any(!is.finite(D)) || any(D < 0)) stop("Invalid KDE grid values.")
    steps <- vapply(axes, function(z) z[2] - z[1], numeric(1))
    W <- array(prod(steps), dim = dim(D))
    for (j in seq_len(d)) {
      w <- rep(1, length(axes[[j]]))
      w[c(1, length(w))] <- 0.5
      W <- sweep(W, j, w, "*")
    }
    dv <- as.vector(D)
    mass <- dv * as.vector(W)
    total_mass <- sum(mass)
    message(sprintf("KDE grid %s | mass %.6f", paste(dim(D), collapse = "x"), total_mass))
    if (is.finite(total_mass) && abs(total_mass - 1) <= 0.01 &&
        total_mass >= cfg$hdr_probability) break
    next_grid <- as.integer(ceiling(1.5 * (grid_size - 1)) + 1)
    if (attempt == 3L || prod(next_grid) > 4e6)
      stop(sprintf("KDE integrated mass %.5f invalid after refinement; inspect domain/grid.", total_mass))
    grid_size <- next_grid
  }

  # Determine the cutoff enclosing the prescribed estimated probability mass.
  ind <- order(dv, decreasing = TRUE)
  cumulative <- cumsum(mass[ind])
  cutoff <- dv[ind[which(cumulative >= cfg$hdr_probability)[1]]]
  if (!is.finite(cutoff) || cutoff <= 0) stop("Invalid HDR density cutoff.")

  # Verify that the estimated HDR does not touch the KDE grid boundary.
  shape <- dim(D)
  border_max <- max(D[c(1L, shape[1]),,], D[, c(1L, shape[2]),], D[,, c(1L, shape[3])])
  if (border_max >= cutoff)
    stop("Estimated HDR touches KDE grid boundary; enlarge kde_padding.")
  if (any(steps / kernel_sd > 0.75))
    warning("Coarse KDE grid relative to bandwidth: ", paste(round(steps / kernel_sd, 3), collapse = ","))

  # Bounding box of the estimated HDR, expanded by two grid steps.
  nodes <- which(D >= cutoff, arr.ind = TRUE)
  box_lo <- box_hi <- numeric(d)
  for (j in seq_len(d)) {
    box_lo[j] <- max(min(axes[[j]]), axes[[j]][min(nodes[, j])] - 2 * steps[j])
    box_hi[j] <- min(max(axes[[j]]), axes[[j]][max(nodes[, j])] + 2 * steps[j])
  }

  list(type = "estimated_KDE", d = d, probability = cfg$hdr_probability,
       fit = fit, H = H, cutoff = cutoff, grid_mass = total_mass,
       hdr_grid_mass = sum(mass[dv >= cutoff]), border_ratio = border_max / cutoff,
       grid_size = dim(D), grid_steps = steps, bandwidth_sd = kernel_sd,
       lower = vapply(axes, min, numeric(1)), upper = vapply(axes, max, numeric(1)),
       box = list(lower = box_lo, upper = box_hi),
       box_volume = prod(box_hi - box_lo))
}


# Membership is evaluated consistently from interpolation of the SAVED KDE grid.
kde_density <- function(X, hdr, chunk_size = 25000L) {
  X <- as.matrix(X)
  y <- numeric(nrow(X))
  if (!nrow(X)) return(y)
  inside <- rowSums(sweep(X, 2, hdr$lower, "<")) == 0L &
            rowSums(sweep(X, 2, hdr$upper, ">")) == 0L
  ix <- which(inside)
  if (length(ix)) for (first in seq.int(1L, length(ix), by = chunk_size)) {
    rows <- ix[first:min(length(ix), first+chunk_size-1L)]
    y[rows] <- as.numeric(stats::predict(hdr$fit, x = X[rows,,drop=FALSE]))
  }
  if (any(!is.finite(y))) stop("KDE interpolation returned nonfinite values.")
  pmax(y, 0)
}
inside_hdr <- function(X, hdr) kde_density(X, hdr) >= hdr$cutoff

# Uniform rejection sampling within the numerically defined KDE-HDR.
# Reference points are independent from the Sobol optimization discretization.
r_uniform_estimated_hdr <- function(n, hdr, seed) {
  set.seed(seed)
  d <- hdr$d
  accepted <- tested <- hits <- batches <- 0L
  chunks <- list()
  while (accepted < n) {
    batches <- batches + 1L
    if (batches > 2000L) stop("Uniform HDR rejection sampler reached safety limit.")
    m <- min(100000L, max(5000L, as.integer(ceiling((n-accepted)*3))))
    U <- matrix(runif(m*d), ncol=d)
    X <- sweep(sweep(U, 2, hdr$box$upper-hdr$box$lower, "*"), 2, hdr$box$lower, "+")
    ok <- inside_hdr(X, hdr)
    tested <- tested + m
    hits <- hits + sum(ok)
    z <- X[ok,,drop=FALSE]
    if (nrow(z)) {
      take <- min(n - accepted, nrow(z))
      chunks[[length(chunks) + 1L]] <- z[seq_len(take), , drop = FALSE]
      accepted <- accepted + take
    }
    if (batches == 1L && !any(ok)) warning("Few HDR points in estimated-HDR bounding box.")
  }
  P <- do.call(rbind, chunks)
  colnames(P) <- paste0("X", seq_len(d))
  list(points = P, seed = seed, n_generated = tested, n_accepted = hits,
       acceptance_rate = hits/tested, volume_estimate = hdr$box_volume*hits/tested)
}

make_discretization <- function(hdr, cfg, replicate) {
  seed <- cfg$seed + 1000L * replicate
  d <- hdr$d
  if (cfg$discretization == "Sobol") {
    U <- qrng::sobol(cfg$sobol_n_box, d=d, randomize="digital.shift", seed=seed)
    phase <- rep(NA_real_,d)
  } else if (cfg$discretization == "RegularGrid") {
    set.seed(seed)
    phase <- runif(d)
    axes <- lapply(seq_len(d), function(j) (seq_len(cfg$regular_n_axis)-1+phase[j])/cfg$regular_n_axis)
    U <- as.matrix(expand.grid(axes, KEEP.OUT.ATTRS=FALSE))
  } else stop("Unknown discretization.")
  X <- sweep(sweep(U, 2, hdr$box$upper-hdr$box$lower, "*"), 2, hdr$box$lower, "+")
  ok <- inside_hdr(X, hdr)
  P <- X[ok, , drop = FALSE]
  if (nrow(P) < cfg$n_candidates) stop("Too few points in KDE-HDR: refine the discretization.")
  colnames(P) <- paste0("X", seq_len(d))
  list(points = P, seed = seed, method = cfg$discretization,
       phase = phase, n_generated = nrow(X), n_hdr = nrow(P),
       volume_estimate = hdr$box_volume * mean(ok))
}
