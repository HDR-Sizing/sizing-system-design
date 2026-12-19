# Clivus: Supplementary Figure S6 and parametric bootstrap diagnostics.
# This script is independent of sizing system optimization.

library(ggplot2)
source("StudentT_HDR.R")

input_file <- "data/Clivus_16.csv"
gamma <- .95
control <- list(df_min = .25, df_max = 10000, em_tol = 1e-10,
                em_maxit = 2000L, profile_tol = 1e-4)
seed <- 20261116L
n_reference <- 500L
n_calibration <- 1999L
simultaneous_level <- .95
upper_tail_fraction <- .10
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

variables <- c("INTERCLINOID_LENGHT", "INTERLACERUM_LENGHT",
               "INTERCONDYLAR_LENGHT", "INTRACRANIAL_CLIVUS_LENGHT")
raw <- read.csv(input_file, check.names = FALSE, colClasses = "numeric")
X <- as.matrix(raw[, variables, drop = FALSE]) * 10
stopifnot(ncol(X) == 4L, all(is.finite(X)))
n <- nrow(X)
d <- ncol(X)
fit <- t_fit(X, control)
gaussian <- t_fit_fixed(X, Inf, control)
D2 <- mahalanobis(X, fit$mu, fit$scale)
U <- t_radial_cdf(D2, d, fit$df)

# All distributional parameters are refitted in every bootstrap sample.
simulate <- function(B, label) {
  ans <- lapply(seq_len(B), function(b) {
    Z <- t_random_standard(n, d, fit$df)
    f <- t_fit(Z, control)
    distance <- mahalanobis(Z, f$mu, f$scale)
    if (b %% 100L == 0L || b == B) cat(label, b, "/", B, "\n")
    list(U = sort(t_radial_cdf(distance, d, f$df)), df = f$df, boundary = f$boundary)
  })
  list(U = do.call(cbind, lapply(ans, function(z) z$U)),
       df = sapply(ans, function(z) z$df),
       boundary = sapply(ans, function(z) z$boundary))
}
set.seed(seed)
reference <- simulate(n_reference, "Reference")
calibration <- simulate(n_calibration, "Calibration")

# Estimate the reference curve, then calibrate its maximum standardized deviation.
null_mean <- rowMeans(reference$U)
null_sd <- apply(reference$U, 1, sd)
Zobs <- (sort(U) - null_mean)/null_sd
Zcal <- sweep(sweep(calibration$U, 1, null_mean, "-"), 1, null_sd, "/")
tail_idx <- seq.int(n - max(1L, ceiling(upper_tail_fraction*n)) + 1L, n)
global_null <- apply(abs(Zcal), 2, max)
upper_null <- apply(Zcal[tail_idx, , drop = FALSE], 2, max)
observed <- c(max(abs(Zobs)), max(Zobs[tail_idx]), max(U), sum(U > gamma))
nulls <- list(global_null, upper_null, calibration$U[n, ], colSums(calibration$U > gamma))
p_values <- sapply(seq_along(nulls), function(k) (1 + sum(nulls[[k]] >= observed[k]))/(n_calibration + 1))
tests <- data.frame(test = c("Global radial goodness of fit (primary)",
    "Upper-tail radial deviation (secondary)", "Maximum fitted radial probability (secondary)",
    sprintf("Number outside nominal %.1f%% t HDR (secondary)", 100*gamma)), observed = observed,
    bootstrap_p = p_values, mc_se_approx = sqrt(p_values*(1-p_values)/(n_calibration+1)),
    n_calibration = n_calibration)

# Simultaneous envelope, calibrated on radial probabilities.
critical <- unname(quantile(global_null, simultaneous_level, type = 1))
lower_U <- pmax(0, null_mean - critical*null_sd)
upper_U <- pmin(1, null_mean + critical*null_sd)
qq <- data.frame(theoretical_t_D2 = t_radial_quantile(ppoints(n), d, fit$df),
                 observed_D2 = sort(D2), observed_radial_U = sort(U),
                 null_mean_U = null_mean, lower_simultaneous_U = lower_U, upper_simultaneous_U = upper_U,
                 reference_D2 = t_radial_quantile(null_mean, d, fit$df),
                 lower_simultaneous_D2 = t_radial_quantile(lower_U, d, fit$df),
                 upper_simultaneous_D2 = t_radial_quantile(upper_U, d, fit$df))
plot_max <- max(qq$observed_D2, qq$theoretical_t_D2, qq$reference_D2)*1.12
qq$upper_plot <- pmin(qq$upper_simultaneous_D2, plot_max)

# AIC, BIC, estimated degrees of freedom and likelihood profile.
k <- d + d*(d+1)/2
comparison <- data.frame(model = c("Gaussian", "Student t (nu estimated)"),
                         parameters = c(k, k+1L), df = c(Inf, fit$df),
                         logLik = c(gaussian$logLik, fit$logLik))
comparison$AIC <- -2*comparison$logLik + 2*comparison$parameters
comparison$BIC <- -2*comparison$logLik + log(n)*comparison$parameters
df_interval <- quantile(calibration$df, c(.025, .975), type = 1, names = FALSE)
model_fit <- data.frame(n = n, d = d, estimated_df = fit$df, fit_status = fit$boundary,
                        df_lower = df_interval[1], df_upper = df_interval[2],
                        observed_outside_HDR = sum(U > gamma),
                        gaussian_limit_fraction = mean(is.infinite(calibration$df)),
                        finite_df_bound_fraction = mean(calibration$boundary != "interior" & is.finite(calibration$df)))
profile <- fit$profile[is.finite(fit$profile$df), ]
profile$likelihood_loss <- 2 * (fit$logLik - profile$logLik)
gaussian_loss <- 2 * (fit$logLik - gaussian$logLik)

# Supplementary Figure S6: reproduce the paper's two panels.
base_theme <- theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank())
p_qq <- ggplot(qq, aes(theoretical_t_D2)) +
  geom_ribbon(aes(ymin = lower_simultaneous_D2, ymax = upper_plot), fill = "#0072B2", alpha = .16) +
  geom_abline(slope = 1, intercept = 0, colour = "grey55", linetype = "dotted") +
  geom_line(aes(y = reference_D2), colour = "#0072B2", linewidth = .7) +
  geom_point(aes(y = observed_D2), size = 1.4) +
  coord_cartesian(ylim = c(0, plot_max)) +
  labs(x = "Theoretical squared scale-Mahalanobis distance", y = "Observed squared scale-Mahalanobis distance") + base_theme
p_profile <- ggplot(profile, aes(df, likelihood_loss)) +
  geom_hline(yintercept = gaussian_loss, colour = "grey45", linetype = "dashed") +
  geom_vline(xintercept = fit$df, colour = "grey45", linetype = "dotted") +
  geom_line(colour = "#0072B2", linewidth = .7) + geom_point(colour = "#0072B2", size = 1.4) +
  scale_x_log10() + coord_cartesian(xlim = c(2, max(profile$df)), ylim = c(0, 40)) +
  labs(x = "Degrees of freedom (log scale)", y = "Twice the log-likelihood loss") + base_theme
plots <- list(Clivus_supp_QQ = p_qq, Clivus_supp_profile = p_profile)
for (nm in names(plots)) {
  ggsave(file.path(out_dir, paste0(nm, ".pdf")), plots[[nm]], width = 7, height = 5, bg = "white")
  ggsave(file.path(out_dir, paste0(nm, ".png")), plots[[nm]], width = 7, height = 5, dpi = 600, bg = "white")
  if (interactive()) { dev.new(); print(plots[[nm]]) }
}

write.csv(tests, file.path(out_dir, "Bootstrap_tests.csv"), row.names = FALSE)
write.csv(comparison, file.path(out_dir, "Gaussian_vs_t.csv"), row.names = FALSE)
write.csv(model_fit, file.path(out_dir, "Student_t_fit.csv"), row.names = FALSE)
write.csv(qq, file.path(out_dir, "QQ_points_envelope.csv"), row.names = FALSE)
write.csv(profile, file.path(out_dir, "df_profile_likelihood.csv"), row.names = FALSE)
saveRDS(list(config = list(seed = seed, gamma = gamma, control = control,
    n_reference = n_reference, n_calibration = n_calibration,
    simultaneous_level = simultaneous_level, upper_tail_fraction = upper_tail_fraction),
    fit = fit, gaussian = gaussian, reference = reference, calibration = calibration,
    tests = tests, comparison = comparison, model_fit = model_fit, qq = qq,
    critical_simultaneous = critical, profile = profile, gaussian_loss = gaussian_loss,
    input_md5 = tools::md5sum(input_file), rng_kind = RNGkind(), session = sessionInfo()),
    file.path("results", "student_t_diagnostics.rds"))
print(comparison, row.names = FALSE)
print(model_fit, row.names = FALSE)
print(tests, row.names = FALSE)
