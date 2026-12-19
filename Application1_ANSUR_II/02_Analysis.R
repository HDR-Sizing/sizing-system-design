# ANSUR II: performance curves, comparison with Brantley and paper summaries.
# Read completed sizing results; neither optimization nor sampling is repeated.

library(dplyr)
library(tidyr)
library(ggplot2)

source("Brantley_Grid.R")

comparison_sample <- "test"  # "test" (Supplementary Figure S4) or "full"
show_sd <- FALSE
plot_K_min <- 20L
plot_K_max <- 38L
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

a <- readRDS(file.path("results", "simulation_full.rds"))
cfg <- a$config
if (length(a$replicates) != cfg$n_replicates) stop("Complete 01_Sizing.R first.")
best <- a$best_by_K
kstar <- a$Kstar
X_full <- rbind(a$train$X, a$test$X)
U <- a$datasets$uniform_HDR
reference <- list(full = rank_grid(X_full), test = rank_grid(a$train$X))
stopifnot(comparison_sample %in% names(reference))
cell_U <- grid_cells(U)$cell
cell_X <- list(full = grid_cells(X_full)$cell, test = grid_cells(a$test$X)$cell)

# Keep K values evaluated in every replicate for both methods.
common_K <- best %>% count(K) %>% filter(n == cfg$n_replicates) %>% pull(K)
compare <- function(sample) {
  ref <- reference[[sample]]
  accommodation <- if (sample == "test") "ANSUR_II_test_all" else "full_all"
  K_values <- common_K[common_K <= nrow(ref)]
  bind_rows(lapply(K_values, function(K) {
    z <- filter(best, .data$K == .env$K)
    cells <- head(ref$cell, K)
    data.frame(K = K, n_replicates = nrow(z),
               Proposed_HDR_coverage = 100 * mean(z$volume_coverage),
               Proposed_HDR_SD = 100 * sd(z$volume_coverage),
               Brantley_HDR_coverage = 100 * mean(cell_U %in% cells),
               Proposed_AR = 100 * mean(z[[accommodation]]),
               Proposed_AR_SD = 100 * sd(z[[accommodation]]),
               Brantley_AR = 100 * mean(cell_X[[sample]] %in% cells),
               sample = sample, n_subjects = length(cell_X[[sample]]), n_HDR_MC = length(cell_U))
  })) %>%
    mutate(HDR_difference_pp = Proposed_HDR_coverage - Brantley_HDR_coverage,
           AR_difference_pp = Proposed_AR - Brantley_AR)
}
comparisons <- lapply(names(reference), compare)
names(comparisons) <- names(reference)
for (sample in names(comparisons)) {
  write.csv(comparisons[[sample]], file.path(out_dir, paste0("Comparison_", sample, ".csv")), row.names = FALSE)
  write.csv(reference[[sample]], file.path(out_dir, paste0("Brantley_grid_", sample, ".csv")), row.names = FALSE)
}

# Check the full-sample reconstruction against the rounded published curve.
published <- brantley_published()
published$reconstructed_pct <- 100 * cumsum(reference$full$n)[published$K] / nrow(X_full)
published$reconstruction_difference_pp <- published$reconstructed_pct - published$published_pct
write.csv(published, file.path(out_dir, "Brantley_published_vs_reconstructed.csv"), row.names = FALSE)

# Supplementary Figure S4: the held-out comparison by default.
comparison <- comparisons[[comparison_sample]] %>%
  filter(K >= plot_K_min, K <= plot_K_max)
if (nrow(comparison) < 2L) stop("Fewer than two common K values in the plot range.")

make_curve <- function(method, measure, rate, sd = NA_real_) {
  data.frame(K = comparison$K, method = method, measure = measure, rate = rate, sd = sd)
}
plot_data <- bind_rows(
  make_curve("Proposed method", "Overall accommodation", comparison$Proposed_AR, comparison$Proposed_AR_SD),
  make_curve("Proposed method", "Geometric HDR coverage", comparison$Proposed_HDR_coverage, comparison$Proposed_HDR_SD),
  make_curve("Brantley grid", "Overall accommodation", comparison$Brantley_AR),
  make_curve("Brantley grid", "Geometric HDR coverage", comparison$Brantley_HDR_coverage)
)
colors <- c("Proposed method" = "#0072B2", "Brantley grid" = "#D55E00")
line_types <- c("Overall accommodation" = "solid", "Geometric HDR coverage" = "longdash")
plot_data$method <- factor(plot_data$method, levels = names(colors))
plot_data$measure <- factor(plot_data$measure, levels = names(line_types))
lower <- plot_data$rate
if (show_sd) lower <- c(lower, plot_data$rate - plot_data$sd)
y_min <- max(0, 5 * floor(min(lower, 100 * cfg$hdr_probability,
                                100 * cfg$target_geometric_coverage, na.rm = TRUE) / 5))
p <- ggplot(plot_data, aes(K, rate, colour = method, linetype = measure,
                          group = interaction(method, measure))) +
  geom_hline(yintercept = 100 * cfg$hdr_probability, colour = "grey65",
             linetype = "dotted", linewidth = .4) +
  geom_hline(yintercept = 100 * cfg$target_geometric_coverage, colour = "grey40",
             linetype = "dotted", linewidth = .45)
if (show_sd && any(is.finite(plot_data$sd))) {
  p <- p + geom_ribbon(data = filter(plot_data, method == "Proposed method", is.finite(sd)),
                       aes(ymin = pmax(0, rate - sd), ymax = pmin(100, rate + sd), fill = method),
                       colour = NA, linetype = 0, alpha = .12, show.legend = FALSE) +
    scale_fill_manual(values = colors)
}
p <- p + geom_line(linewidth = .85) +
  geom_point(size = 1.5, show.legend = FALSE) +
  scale_colour_manual(values = colors) +
  scale_linetype_manual(values = line_types) +
  scale_x_continuous(breaks = comparison$K) +
  scale_y_continuous(breaks = sort(unique(c(seq(0, 100, 5), 100 * cfg$target_geometric_coverage)))) +
  coord_cartesian(ylim = c(y_min, 100.5)) +
  labs(x = "Number of prototypes (K)", y = "Rate (%)", colour = NULL, linetype = NULL) +
  guides(colour = guide_legend(order = 1, nrow = 1, override.aes = list(linetype = "solid")),
         linetype = guide_legend(order = 2, nrow = 1, override.aes = list(colour = "black"))) +
  theme_bw(base_size = 11) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.box = "vertical", legend.text = element_text(size = 10),
        legend.key.width = grid::unit(1.3, "cm"), panel.grid.minor = element_blank())
stem <- file.path(out_dir, paste0("ANSUR_Brantley_comparison_", comparison_sample))
ggsave(paste0(stem, ".pdf"), p, width = 6, height = 5, bg = "white")
ggsave(paste0(stem, ".png"), p, width = 6, height = 5, dpi = 300, bg = "white")
write.csv(comparison, paste0(stem, "_summary.csv"), row.names = FALSE)
write.csv(plot_data, paste0(stem, "_plot_data.csv"), row.names = FALSE)
if (interactive()) print(p)

# Summarize each replicate at its own K*, without reselecting the solution.
selected <- left_join(kstar, best, by = c("replicate", "K_star" = "K"), na_matches = "never")
write.csv(selected, file.path(out_dir, "Selected_systems_by_replicate.csv"), row.names = FALSE)
rates <- c("grid_coverage", "volume_coverage", "gaussian_all", "gaussian_in_HDR",
           "gaussian_outside_HDR", "observed_all", "observed_in_HDR", "observed_outside_HDR",
           "ANSUR_II_test_all", "ANSUR_II_test_in_HDR", "ANSUR_II_test_outside_HDR", "full_all",
           "overlap_rate", "ANSUR_II_test_overlap_rate")
fits <- c("fit_mean", "fit_rms", "fit_p90", "ANSUR_II_test_fit_mean",
          "ANSUR_II_test_fit_rms", "ANSUR_II_test_fit_p90")
summarize_performance <- function(z) {
  bind_rows(lapply(c(rates, fits), function(v) {
    x <- z[[v]][is.finite(z[[v]])] * if (v %in% rates) 100 else 1
    data.frame(measure = v, unit = if (v %in% rates) "%" else "mm",
               n = length(x), mean = if (length(x)) mean(x) else NA_real_, sd = sd(x),
               min = if (length(x)) min(x) else NA_real_,
               max = if (length(x)) max(x) else NA_real_)
  }))
}
chosen <- filter(selected, !is.na(K_star))
# Prototype dimensions at the selected K* in each replicate.
if (nrow(chosen)) {
  prototypes <- bind_rows(lapply(seq_len(nrow(chosen)), function(i) {
    r <- chosen$replicate[i]
    K <- chosen$K_star[i]
    sol <- a$replicates[[r]]$solutions[[as.character(K)]]
    C <- sol$starts[[sol$best_start]]$centers
    data.frame(replicate = r, K_star = K, prototype = seq_len(K),
               center_waist = C[, 1], center_crotch = C[, 2],
               lower_waist = C[, 1] - cfg$cube_side[1]/2, upper_waist = C[, 1] + cfg$cube_side[1]/2,
               lower_crotch = C[, 2] - cfg$cube_side[2]/2, upper_crotch = C[, 2] + cfg$cube_side[2]/2)
  }))
  write.csv(prototypes, file.path(out_dir, "Selected_prototypes.csv"), row.names = FALSE)
}
selected_summary <- summarize_performance(chosen)
by_K <- bind_rows(lapply(split(best, best$K), function(z) data.frame(K = z$K[1], summarize_performance(z))))
write.csv(selected_summary, file.path(out_dir, "Selected_systems_summary.csv"), row.names = FALSE)
write.csv(by_K, file.path(out_dir, "Performance_by_K.csv"), row.names = FALSE)

# Numerical results reported in the main manuscript.
K <- chosen$K_star
study <- data.frame(n_train = nrow(a$train$X), n_test = nrow(a$test$X),
                    n_train_in_HDR = sum(a$flags$train), n_test_in_HDR = sum(a$flags$test),
                    HDR_area_mm2 = a$hdr$exact_volume, n_replicates = nrow(kstar),
                    n_selection_target = nrow(chosen), n_independent_target = sum(chosen$reached_target_volume),
                    K_median = if (length(K)) median(K) else NA_real_,
                    K_min = if (length(K)) min(K) else NA_real_, K_max = if (length(K)) max(K) else NA_real_)
write.csv(study, file.path(out_dir, "Study_summary.csv"), row.names = FALSE)
at_26 <- bind_rows(lapply(comparisons, function(z) filter(z, K == 26L))) %>%
  left_join(select(published, K, published_pct), by = "K")
write.csv(at_26, file.path(out_dir, "K26_comparison.csv"), row.names = FALSE)
print(study, row.names = FALSE)
print(selected_summary, row.names = FALSE)
print(at_26, row.names = FALSE)
