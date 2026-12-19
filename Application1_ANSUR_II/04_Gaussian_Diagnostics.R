# Additional diagnostic analysis of the fitted Gaussian distribution.
# The same training sample is retrieved from the sizing archive.

library(ggplot2)

mc <- list(seed = 20261116L, n_reference = 2000L, n_calibration = 10000L,
           simultaneous_level = .95, upper_tail_fraction = .10,
           n_extreme_labels = 6L, n_extreme_table = 15L)
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

a <- readRDS(file.path("results", "simulation_full.rds"))
X <- a$train$X
ids <- a$train$ids
hdr <- a$hdr
n <- nrow(X)
d <- ncol(X)
D2 <- as.numeric(mahalanobis(X, hdr$mu, hdr$Sigma))
ord <- order(D2)
D2_order <- D2[ord]

# Internally studentized distances are affine invariant under normality.
# Simulate from N_d(0, I) and refit the mean and covariance in each sample.
null_sample_ordered <- function(n, d) {
  Z <- matrix(rnorm(n * d), nrow = n, ncol = d)
  sort(as.numeric(mahalanobis(Z, colMeans(Z), cov(Z))))
}
do.call(RNGkind, as.list(a$rng_kind))
set.seed(mc$seed)
reference <- replicate(mc$n_reference, null_sample_ordered(n, d))
calibration <- replicate(mc$n_calibration, null_sample_ordered(n, d))
null_mean <- rowMeans(reference)
null_sd <- apply(reference, 1L, sd)
Zobs <- (D2_order - null_mean) / null_sd
Zcal <- sweep(sweep(calibration, 1L, null_mean, "-"), 1L, null_sd, "/")
tail_idx <- seq.int(max(1L, ceiling((1 - mc$upper_tail_fraction) * n)), n)

T_global_obs <- max(abs(Zobs))
T_global_cal <- apply(abs(Zcal), 2L, max)
T_upper_obs <- max(Zobs[tail_idx])
T_upper_cal <- apply(Zcal[tail_idx, , drop = FALSE], 2L, max)
D2_max_obs <- max(D2)
D2_max_cal <- calibration[n, ]
n_out_obs <- sum(D2 > hdr$q)
n_out_cal <- colSums(calibration > hdr$q)
mc_p <- function(observed, null) (1 + sum(null >= observed)) / (length(null) + 1)
tests <- data.frame(
  test = c("Global maximum absolute standardized deviation", "Upper-tail maximum standardized deviation",
           "Maximum squared Mahalanobis distance", sprintf("Number outside nominal %.0f%% Gaussian HDR", 100 * hdr$probability)),
  observed = c(T_global_obs, T_upper_obs, D2_max_obs, n_out_obs),
  monte_carlo_p = c(mc_p(T_global_obs, T_global_cal), mc_p(T_upper_obs, T_upper_cal),
                    mc_p(D2_max_obs, D2_max_cal), mc_p(n_out_obs, n_out_cal)),
  n_calibration = mc$n_calibration)
tests$mc_se_approx <- sqrt(tests$monte_carlo_p * (1 - tests$monte_carlo_p) / (mc$n_calibration + 1))

# The global statistic determines the simultaneous (not pointwise) envelope.
# Reference and calibration simulations are independent.
critical <- as.numeric(quantile(T_global_cal, probs = mc$simultaneous_level, type = 1L))
qq <- data.frame(theoretical_chi2 = qchisq(ppoints(n), df = d),
                 observed_D2 = D2_order, null_mean = null_mean,
                 lower_simultaneous = pmax(0, null_mean - critical * null_sd),
                 upper_simultaneous = null_mean + critical * null_sd,
                 subject_ID = ids[ord], point_rank = seq_len(n))
qq$outside_simultaneous <- qq$observed_D2 < qq$lower_simultaneous | qq$observed_D2 > qq$upper_simultaneous

extreme_rows <- head(order(D2, decreasing = TRUE), mc$n_extreme_table)
extreme <- data.frame(subject_ID = ids[extreme_rows], training_row = extreme_rows,
                      original_row = a$train$rows[extreme_rows],
                      squared_Mahalanobis = D2[extreme_rows], distance_Mahalanobis = sqrt(D2[extreme_rows]),
                      outside_gaussian_HDR = D2[extreme_rows] > hdr$q, X[extreme_rows, , drop = FALSE])

# Save the original reference and calibration ensembles, not just their summaries.
diagnostics <- list(config = mc, hdr = hdr, train = a$train, D2 = D2,
                    reference_ordered_D2 = reference, calibration_ordered_D2 = calibration,
                    null_reference_mean = null_mean, null_reference_sd = null_sd,
                    critical_simultaneous = critical, global_null = T_global_cal,
                    upper_null = T_upper_cal, maximum_null = D2_max_cal, outside_count_null = n_out_cal,
                    qq = qq, tests = tests, extreme = extreme, rng_kind = RNGkind(), session = sessionInfo())
saveRDS(diagnostics, file.path("results", "gaussian_diagnostics.rds"))
write.csv(tests, file.path(out_dir, "Monte_Carlo_tests.csv"), row.names = FALSE)
write.csv(qq, file.path(out_dir, "QQ_points_envelope.csv"), row.names = FALSE)
write.csv(extreme, file.path(out_dir, "Extreme_subjects.csv"), row.names = FALSE)
print(tests, row.names = FALSE)

# The diagonal is an asymptotic guide; the Monte Carlo mean is the finite-sample reference.
p <- ggplot(qq, aes(theoretical_chi2)) +
  geom_ribbon(aes(ymin = lower_simultaneous, ymax = upper_simultaneous), fill = "#4C88AE", alpha = .20) +
  geom_abline(intercept = 0, slope = 1, linetype = "dotted", color = "#888888") +
  geom_line(aes(y = null_mean), color = "#2C739B", linewidth = .85) +
  geom_point(aes(y = observed_D2, color = outside_simultaneous), size = 1.65) +
  scale_color_manual(values = c("FALSE" = "#263945", "TRUE" = "#BF553B"), guide = "none") +
  labs(title = "ANSUR | Mahalanobis Q-Q plot under multivariate normality",
       subtitle = sprintf("n = %d, d = %d | Simultaneous %.0f%% Monte Carlo envelope | global p = %.4g",
                          n, d, 100 * mc$simultaneous_level, tests$monte_carlo_p[1]),
       x = expression("Theoretical "*chi[2]^2*" quantiles"), y = "Observed squared Mahalanobis distance",
       caption = "Shaded: simultaneous null envelope. Blue: Monte Carlo reference mean. Dotted: asymptotic identity line.") +
  theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title.position = "plot")

p_tail <- p +
  geom_text(data = tail(qq, mc$n_extreme_labels), aes(y = observed_D2, label = subject_ID),
            nudge_x = -.12, vjust = -.65, check_overlap = TRUE, size = 3.3) +
  coord_cartesian(xlim = c(qchisq(.80, df = d), 1.06 * max(qq$theoretical_chi2)), clip = "off") +
  labs(title = "ANSUR | Upper tail of the Mahalanobis Q-Q plot",
       subtitle = sprintf("Upper-tail Monte Carlo p = %.4g | largest-distance p = %.4g",
                          tests$monte_carlo_p[2], tests$monte_carlo_p[3]))
plots <- list(Mahalanobis_QQ_simultaneous = p, Mahalanobis_QQ_upper_tail = p_tail)
for (nm in names(plots)) {
  ggsave(file.path(out_dir, paste0(nm, ".pdf")), plots[[nm]], width = 10, height = 6.5)
  ggsave(file.path(out_dir, paste0(nm, ".png")), plots[[nm]], width = 10, height = 6.5, dpi = 300)
  if (interactive()) {
    dev.new()
    print(plots[[nm]])
  }
}
