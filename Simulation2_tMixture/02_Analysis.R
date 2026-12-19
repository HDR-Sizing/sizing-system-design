# Simulation study 2: Performance curves and summary of selected sizing systems

library(dplyr)
library(tidyr)
library(ggplot2)

separation <- 4
show_sd <- FALSE
plot_K_min <- 5L
plot_y_min <- 50
figure_width <- 8
figure_height <- 4.5
scenario <- paste0("sep_", gsub("\\.", "_", as.character(separation)))
out_dir <- file.path("figures", scenario)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read completed results; no KDE refitting or optimization.
a <- readRDS(file.path("results", scenario, "simulation_full.rds"))
cfg <- a$config
if (length(a$replicates) != cfg$n_replicates) stop("Incomplete simulation.")
best <- a$best_by_K

# Performance as a function of K, retaining the number of valid replicates.
measures <- c(volume_coverage = "Geometric HDR coverage",
              out_sample = "Overall accommodation",
              out_cond_hdr = "Accommodation within HDR",
              out_cond_outside = "Accommodation outside HDR",
              train_sample = "Training accommodation",
              grid_coverage = "Discretization coverage")
curve_summary <- best %>%
  select(replicate, K, all_of(names(measures))) %>%
  pivot_longer(all_of(names(measures)), names_to = "measure", values_to = "value") %>%
  group_by(K, measure) %>%
  summarise(n_replicates = n(), n_valid = sum(is.finite(value)),
            mean = if (n_valid > 0) 100 * mean(value[is.finite(value)]) else NA_real_,
            sd = if (n_valid > 1) 100 * sd(value[is.finite(value)]) else NA_real_,
            .groups = "drop") %>%
  mutate(n_total = cfg$n_replicates)
write.csv(curve_summary, file.path(out_dir, "Performance_by_K.csv"), row.names = FALSE)

# Avoid averaging over a selected subset of replicates after early stopping.
plot_data <- curve_summary %>%
  filter(K >= plot_K_min, measure %in% names(measures)[1:3], n_valid == n_total) %>%
  group_by(K) %>% filter(n() == 3L, all(is.finite(mean))) %>% ungroup() %>%
  mutate(measure = factor(measure, levels = names(measures)[1:3],
                           labels = unname(measures[1:3])))
if (n_distinct(plot_data$K) < 2L) stop("Fewer than two eligible K values. Reduce plot_K_min.")
lower_values <- plot_data$mean
if (show_sd) lower_values <- c(lower_values, plot_data$mean - plot_data$sd)
y_min <- max(0, min(plot_y_min, 10 * floor(min(lower_values, na.rm = TRUE) / 10)))

palette <- setNames(c("#0072B2", "#D55E00", "#009E73"), measures[1:3])
line_types <- setNames(c("solid", "longdash", "dotted"), measures[1:3])
fig <- ggplot(plot_data, aes(K, mean, colour = measure, linetype = measure, group = measure)) +
  geom_hline(yintercept = 100 * cfg$target_geometric_coverage, linetype = "dashed",
             colour = "grey40", linewidth = .45) +
  geom_hline(yintercept = 100 * cfg$hdr_probability, linetype = "dashed",
             colour = "grey65", linewidth = .4)
if (show_sd) {
  fig <- fig + geom_ribbon(aes(ymin = pmax(0, mean - sd), ymax = pmin(100, mean + sd),
                            fill = measure), alpha = .10, colour = NA,
                          linetype = 0, show.legend = FALSE, na.rm = TRUE) +
    scale_fill_manual(values = palette)
}
fig <- fig + geom_line(linewidth = .75) + geom_point(size = 1.3) +
  scale_colour_manual(values = palette) + scale_linetype_manual(values = line_types) +
  scale_x_continuous(breaks = scales::breaks_pretty(6)) +
  scale_y_continuous(breaks = seq(0, 100, 10)) +
  coord_cartesian(ylim = c(y_min, 100)) +
  labs(x = "Number of prototypes (K)", y = "Rate (%)", colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1)) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 9), legend.key.width = grid::unit(1.1, "cm"),
        panel.grid.minor = element_blank())
ggsave(file.path(out_dir, "Figure_4.pdf"), fig, width = figure_width, height = figure_height)
ggsave(file.path(out_dir, "Figure_4.png"), fig, width = figure_width, height = figure_height, dpi = 300)
if (interactive()) {
  dev.new()
  print(fig)
}

# Evaluate each replicate at its own selected K*, not a common K.
selected <- a$Kstar %>% left_join(best, by = c("replicate", "K_star" = "K"), na_matches = "never")
if (any(!is.na(selected$K_star) & is.na(selected$grid_coverage))) stop("Missing solution at a recorded K*.")
selected <- left_join(selected, a$HDR_by_replicate, by = "replicate")
write.csv(selected, file.path(out_dir, "Selected_systems_by_replicate.csv"), row.names = FALSE)
w <- filter(selected, !is.na(K_star))
fmt_mean <- function(x, digits = 2L) {
  x <- x[is.finite(x)]
  if (!length(x)) return("--")
  if (length(x) == 1L) return(sprintf("%.*f (SD unavailable)", digits, x))
  sprintf("%.*f (%.*f)", digits, mean(x), digits, sd(x))
}
fmt_K <- function(x) {
  if (!length(x)) return("--")
  sprintf("%g [%g, %g]", median(x), min(x), max(x))
}
n <- nrow(selected)
m <- nrow(w)
confirmed <- sum(w$reached_target_volume %in% TRUE)
labels <- c("Estimated HDR volume (all replicates)", "Test probability within estimated HDR (%) (all replicates)",
            "Replicates reaching selection target", "Selected number of prototypes (K*)",
            "Discretization coverage (%)", "Independent geometric coverage (%)", "Overall accommodation (%)",
            "Accommodation within HDR (%)", "Accommodation outside HDR (%)", "Training accommodation (%)",
            "Mean minimum fit loss", "RMS minimum fit loss", "90th percentile of minimum fit loss",
            "Selected systems reaching independent target")
values <- c(fmt_mean(selected$HDR_volume_independent), fmt_mean(100 * selected$HDR_probability_test),
            sprintf("%d/%d", m, n), fmt_K(w$K_star), fmt_mean(100 * w$grid_coverage),
            fmt_mean(100 * w$volume_coverage), fmt_mean(100 * w$out_sample),
            fmt_mean(100 * w$out_cond_hdr), fmt_mean(100 * w$out_cond_outside),
            fmt_mean(100 * w$train_sample), fmt_mean(w$fit_mean, 3), fmt_mean(w$fit_rms, 3),
            fmt_mean(w$fit_p90, 3), if (m) sprintf("%d/%d", confirmed, m) else "--")
tab <- data.frame(Measure = labels, Value = values)
write.csv(tab, file.path(out_dir, "Selected_systems.csv"), row.names = FALSE)
print(tab, row.names = FALSE)
