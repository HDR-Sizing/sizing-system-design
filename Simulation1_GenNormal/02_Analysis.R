# Simulation study 1: Performance curves and summary of selected sizing systems

library(dplyr)
library(tidyr)
library(ggplot2)

p_values <- c(0.75, 1, 2, 4)
show_sd <- FALSE
plot_K_min <- 5L
plot_y_min <- 50
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

# Read the completed simulations; do not generate data or optimize again.
a <- lapply(p_values, function(p) {
  z <- readRDS(file.path("results", paste0("p", p), "simulation_full.rds"))
  if (length(z$replicates) != z$config$n_replicates) stop("Incomplete simulation for p = ", p)
  z
})
best <- bind_rows(lapply(a, function(z) mutate(z$best_by_K, p = z$hdr$p)))
kstar <- bind_rows(lapply(a, function(z) mutate(z$Kstar, p = z$hdr$p)))
settings <- bind_rows(lapply(a, function(z) {
  data.frame(p = z$hdr$p, gamma = z$config$gamma, tau = z$config$tau,
             n_replicates = z$config$n_replicates, HDR_volume = z$hdr$exact_volume)
}))
stopifnot(length(unique(settings$gamma)) == 1, length(unique(settings$tau)) == 1)

# Performance as a function of K.
measures <- c(volume_coverage = "Geometric HDR coverage",
              out_sample = "Overall accommodation",
              out_cond_hdr = "Accommodation within HDR",
              out_cond_outside = "Accommodation outside HDR")
curve_summary <- best %>%
  select(p, replicate, K, all_of(names(measures))) %>%
  pivot_longer(all_of(names(measures)), names_to = "measure", values_to = "value") %>%
  group_by(p, K, measure) %>%
  summarise(n_replicates = n(), mean = 100 * mean(value, na.rm = TRUE),
            sd = 100 * sd(value, na.rm = TRUE),
            .groups = "drop") %>%
  left_join(select(settings, p, n_total = n_replicates), by = "p")
write.csv(curve_summary, file.path(out_dir, "Performance_by_K.csv"), row.names = FALSE)

# Early stopping can change the set of replicates contributing at large K.
plot_data <- curve_summary %>%
  filter(K >= plot_K_min, measure != "out_cond_outside",
         n_replicates == n_total) %>%
  mutate(p = factor(p, levels = p_values,
                    labels = sprintf("(%s) p = %g", letters[seq_along(p_values)], p_values)),
         measure = factor(measure, levels = names(measures)[1:3],
                          labels = unname(measures[1:3])))
if (n_distinct(plot_data$p) != length(p_values)) {
  stop("At least one scenario has no eligible K >= plot_K_min. Reduce plot_K_min.")
}
# Use a common vertical scale without clipping any displayed mean or SD band.
lower_values <- plot_data$mean
if (show_sd) lower_values <- c(lower_values, plot_data$mean - plot_data$sd)
y_min <- max(0, min(plot_y_min, 10 * floor(min(lower_values, na.rm = TRUE) / 10)))

palette <- setNames(c("#0072B2", "#D55E00", "#009E73"), measures[1:3])
line_types <- setNames(c("solid", "longdash", "dotted"), measures[1:3])
fig <- ggplot(plot_data, aes(K, mean, colour = measure, linetype = measure, group = measure)) +
  geom_hline(yintercept = 100 * settings$tau[1], linetype = "dashed",
             colour = "grey40", linewidth = .45) +
  geom_hline(yintercept = 100 * settings$gamma[1], linetype = "dashed",
             colour = "grey65", linewidth = .4)
if (show_sd) {
  fig <- fig + geom_ribbon(aes(ymin = pmax(0, mean - sd), ymax = pmin(100, mean + sd),
                           fill = measure), alpha = .10, colour = NA,
                        linetype = 0, show.legend = FALSE, na.rm = TRUE) +
    scale_fill_manual(values = palette)
}
fig <- fig + geom_line(linewidth = .75, na.rm = TRUE) +
  geom_point(size = 1.3, na.rm = TRUE) +
  facet_wrap(~p, ncol = 2, scales = "free_x", drop = FALSE) +
  scale_colour_manual(values = palette) +
  scale_linetype_manual(values = line_types) +
  scale_x_continuous(breaks = scales::breaks_pretty(6)) +
  scale_y_continuous(breaks = seq(0, 100, 10)) +
  coord_cartesian(ylim = c(y_min, 100)) +
  labs(x = "Number of prototypes (K)", y = "Rate (%)", colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(nrow = 1, byrow = TRUE),
         linetype = guide_legend(nrow = 1, byrow = TRUE)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", panel.grid.minor = element_blank(),
        strip.background = element_blank(), strip.text = element_text(face = "bold"))
ggsave(file.path(out_dir, "Performance.pdf"), fig, width = 6, height = 6)
ggsave(file.path(out_dir, "Performance.png"), fig, width = 6, height = 6, dpi = 300)
if (interactive()) {
  dev.new()
  print(fig)
}

# Performance at each replicate's selected K*.
selected <- kstar %>% left_join(best, by = c("p", "replicate", "K_star" = "K"), na_matches = "never")
if (any(!is.na(selected$K_star) & is.na(selected$grid_coverage))) stop("Missing solution at a recorded K*.")
write.csv(selected, file.path(out_dir, "Selected_systems_by_replicate.csv"), row.names = FALSE)
fmt_mean <- function(x, digits = 2L) {
  x <- x[is.finite(x)]
  if (!length(x)) return("--")
  if (length(x) == 1L) return(sprintf("%.*f (SD unavailable)", digits, x))
  sprintf("%.*f (%.*f)", digits, mean(x), digits, sd(x))
}
fmt_K <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return("--")
  sprintf("%g [%g, %g]", median(x), min(x), max(x))
}
make_column <- function(i) {
  z <- filter(selected, p == p_values[i])
  w <- filter(z, !is.na(K_star))
  n <- nrow(z)
  m <- nrow(w)
  confirmed <- sum(w$reached_target_volume %in% TRUE)
  c(sprintf("%.2f", settings$HDR_volume[i]), sprintf("%d/%d", m, n), fmt_K(w$K_star),
    fmt_mean(100*w$grid_coverage), fmt_mean(100*w$volume_coverage), fmt_mean(100*w$out_sample),
    fmt_mean(100*w$out_cond_hdr), fmt_mean(100*w$out_cond_outside), fmt_mean(w$fit_mean, 3),
    fmt_mean(w$fit_rms, 3), fmt_mean(w$fit_p90, 3), if (m) sprintf("%d/%d", confirmed, m) else "--")
}
labels <- c("HDR volume", "Replicates reaching selection target", "Selected number of prototypes (K*)",
  "Discretization coverage (%)", "Independent geometric coverage (%)", "Overall accommodation (%)",
  "Accommodation within HDR (%)", "Accommodation outside HDR (%)", "Mean minimum fit loss", "RMS minimum fit loss",
  "90th percentile of minimum fit loss", "Selected systems reaching independent target")
tab <- data.frame(Measure = labels, check.names = FALSE)
for (i in seq_along(p_values)) tab[[paste0("p = ", p_values[i])]] <- make_column(i)
write.csv(tab, file.path(out_dir, "Selected_systems.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
