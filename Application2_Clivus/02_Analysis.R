# Clivus: performance curves and summaries of selected sizing systems.

library(dplyr)
library(tidyr)
library(ggplot2)
source("SizingSystem_Core.R")

show_sd <- FALSE
complete_replicates_only <- FALSE
include_synthetic <- TRUE
synthetic_files <- c(rsdv = "results/Clivus_rsdv.rds", synthpop = "results/Clivus_synthpop.rds")
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

a <- readRDS("results/simulation_full.rds")
cfg <- a$config
if (length(a$replicates) != cfg$n_replicates) stop("Complete 01_Sizing.R first.")
best <- a$best_by_K
kstar <- a$Kstar

# Evaluate the two generated, fixed synthetic samples on the winning centers only.
if (include_synthetic) {
  if (!all(file.exists(synthetic_files))) stop("Run 00_Synthetic_Data.R first.")
  synthetic <- lapply(synthetic_files, function(path) {
    X <- as.matrix(readRDS(path)[, cfg$variables, drop = FALSE]) * cfg$input_to_mm
    stopifnot(all(is.finite(X)))
    X
  })
  rates <- bind_rows(lapply(seq_len(nrow(best)), function(i) {
    r <- best$replicate[i]
    K <- best$K[i]
    sol <- a$replicates[[r]]$solutions[[as.character(K)]]
    C <- sol$starts[[sol$best_start]]$centers
    n_hit <- sapply(synthetic, function(X) sum(sizing_covered(X, C, cfg$cube_side)))
    n_total <- sapply(synthetic, nrow)
    data.frame(replicate = r, K = K, generator = names(synthetic),
               n = unname(n_total), n_accommodated = unname(n_hit),
               accommodation_rate = unname(n_hit/n_total))
  }))
  best <- left_join(best, pivot_wider(select(rates, replicate, K, generator, accommodation_rate),
                    names_from = generator, values_from = accommodation_rate), by = c("replicate", "K"))
  write.csv(rates, file.path(out_dir, "Synthetic_rates_by_replicate.csv"), row.names = FALSE)
}

# Main manuscript: means across available replicates, with the contributing n.
measures <- c(volume_coverage = "Geometric HDR coverage",
              observed_all = "Observed accommodation",
              observed_in_HDR = "Observed accommodation within HDR",
              t_all = "Student t accommodation",
              rsdv = "Synthetic SDV accommodation",
              synthpop = "Synthetic synthpop accommodation")
if (!include_synthetic) measures <- measures[1:4]
performance <- best %>%
  select(replicate, K, all_of(names(measures))) %>%
  pivot_longer(all_of(names(measures)), names_to = "measure", values_to = "rate") %>%
  group_by(K, measure) %>%
  summarise(n = n(), mean = 100 * mean(rate), sd = 100 * sd(rate), .groups = "drop")
write.csv(performance, file.path(out_dir, "Performance_by_K.csv"), row.names = FALSE)

plot_data <- performance %>%
  filter(!complete_replicates_only | n == cfg$n_replicates) %>%
  mutate(measure = factor(measure, levels = names(measures), labels = unname(measures)))
counts <- plot_data %>% distinct(K, n) %>% arrange(K)
axis_labels <- ifelse(counts$n == cfg$n_replicates, as.character(counts$K), paste0(counts$K, "*"))
palette <- setNames(c("#0072B2", "#D55E00", "#009E73", "#8055A0", "#555555", "#CC79A7")[seq_along(measures)], measures)
line_types <- setNames(c("solid", "longdash", "dotted", "dotdash", "dashed", "twodash")[seq_along(measures)], measures)
p <- ggplot(plot_data, aes(K, mean, colour = measure, linetype = measure, group = measure)) +
  geom_hline(yintercept = 100 * c(cfg$hdr_probability, cfg$target_geometric_coverage),
             colour = "grey55", linetype = "dashed", linewidth = .4)
if (show_sd) {
  p <- p + geom_ribbon(data = filter(plot_data, is.finite(sd)),
                       aes(ymin = pmax(0, mean - sd), ymax = pmin(100, mean + sd), fill = measure),
                       alpha = .10, colour = NA, linetype = 0, show.legend = FALSE) +
    scale_fill_manual(values = palette)
}
y_lower <- if (show_sd) min(plot_data$mean - replace_na(plot_data$sd, 0)) else min(plot_data$mean)
y_min <- max(0, min(90, 5 * floor(y_lower/5)))
p <- p + geom_line(linewidth = .75) + geom_point(size = 1.5) +
  scale_colour_manual(values = palette) + scale_linetype_manual(values = line_types) +
  scale_x_continuous(breaks = counts$K, labels = axis_labels) +
  scale_y_continuous(breaks = sort(unique(c(seq(0, 100, 5), 99)))) +
  coord_cartesian(ylim = c(y_min, 100.3)) +
  labs(x = "Number of prototypes (K)", y = "Rate (%)", colour = NULL, linetype = NULL,
       caption = if (any(counts$n < cfg$n_replicates)) paste0("* Available replicates: ",
         paste0("K = ", counts$K[counts$n < cfg$n_replicates], " (",
                counts$n[counts$n < cfg$n_replicates], "/", cfg$n_replicates, ")", collapse = "; "))) +
  guides(colour = guide_legend(nrow = 3, byrow = TRUE), linetype = guide_legend(nrow = 3, byrow = TRUE)) +
  theme_bw(base_size = 11) + theme(panel.grid.minor = element_blank(),
    legend.position = "bottom", legend.key.width = grid::unit(1.1, "cm"), legend.text = element_text(size = 9))
ggsave(file.path(out_dir, "Clivus_performance.pdf"), p, width = 6, height = 6, bg = "white")
ggsave(file.path(out_dir, "Clivus_performance.png"), p, width = 6, height = 6, dpi = 600, bg = "white")
write.csv(plot_data, file.path(out_dir, "Performance_plot_data.csv"), row.names = FALSE)
if (interactive()) print(p)

# Each replicate is evaluated at its own selected K*.
selected <- left_join(kstar, best, by = c("replicate", "K_star" = "K"), na_matches = "never")
write.csv(selected, file.path(out_dir, "Selected_systems_by_replicate.csv"), row.names = FALSE)
chosen <- filter(selected, !is.na(K_star))
rate_cols <- c("grid_coverage", "volume_coverage", "t_all", "t_in_HDR", "t_outside_HDR",
               "observed_all", "observed_in_HDR", "observed_outside_HDR", "overlap_rate")
if (include_synthetic) rate_cols <- c(rate_cols, names(synthetic_files))
fit_cols <- c("fit_mean", "fit_rms", "fit_p90")
summary_selected <- bind_rows(lapply(c(rate_cols, fit_cols), function(v) {
  x <- chosen[[v]][is.finite(chosen[[v]])] * if (v %in% rate_cols) 100 else 1
  data.frame(measure = v, unit = if (v %in% rate_cols) "%" else "mm",
             n = length(x), mean = mean(x), sd = sd(x),
             min = if (length(x)) min(x) else NA_real_, max = if (length(x)) max(x) else NA_real_)
}))
write.csv(summary_selected, file.path(out_dir, "Selected_systems_summary.csv"), row.names = FALSE)
K <- chosen$K_star
study <- data.frame(n = nrow(a$data), n_in_HDR = sum(a$flags$observed), estimated_df = a$hdr$df,
                    HDR_volume_mm4 = a$hdr$exact_volume, n_replicates = nrow(kstar),
                    n_selection_target = nrow(chosen), n_independent_target = sum(chosen$reached_target_volume),
                    K_median = if (length(K)) median(K) else NA_real_,
                    K_min = if (length(K)) min(K) else NA_real_, K_max = if (length(K)) max(K) else NA_real_)
write.csv(study, file.path(out_dir, "Study_summary.csv"), row.names = FALSE)
print(study, row.names = FALSE)
print(summary_selected, row.names = FALSE)
