# Main manuscript: geometric comparison with Brantley's sizing system.

library(ggplot2)

source("Gaussian_HDR.R")
source("Brantley_Grid.R")
source("SizingSystem_Core.R")

geometry_sample <- "full"  # "full" (main manuscript) or "test"
replicate_show <- 1L
K <- 26L
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

a <- readRDS(file.path("results", "simulation_full.rds"))
cfg <- a$config
hdr <- a$hdr
if (length(a$replicates) != cfg$n_replicates) stop("Complete 01_Sizing.R first.")
if (geometry_sample == "full") {
  X <- rbind(a$train$X, a$test$X)
  reference <- rank_grid(X)
} else if (geometry_sample == "test") {
  X <- a$test$X
  reference <- rank_grid(a$train$X)
} else stop("geometry_sample must be 'full' or 'test'.")

# Retrieve one winning configuration, not an average of prototype centers.
sol <- a$replicates[[replicate_show]]$solutions[[as.character(K)]]
if (is.null(sol) || K > nrow(reference)) stop("No available comparison at this K.")
C <- sol$starts[[sol$best_start]]$centers
R <- as.matrix(head(reference, K)[, cfg$variables, drop = FALSE])
ellipse <- gaussian_hdr_boundary(hdr)
side <- cfg$cube_side
make_rectangles <- function(centers, method) {
  data.frame(prototype = seq_len(nrow(centers)), method = method,
             x = centers[, 1], y = centers[, 2],
             xmin = centers[, 1] - side[1]/2, xmax = centers[, 1] + side[1]/2,
             ymin = centers[, 2] - side[2]/2, ymax = centers[, 2] + side[2]/2)
}
rects <- rbind(make_rectangles(C, "Proposed method"), make_rectangles(R, "Brantley grid"))
rects$method <- factor(rects$method, levels = c("Proposed method", "Brantley grid"))
pts <- data.frame(x = X[, 1], y = X[, 2])

# Identical observations, axes and fitted HDR in both panels.
p <- ggplot() +
  geom_point(data = pts, aes(x, y), size = .5, alpha = .25) +
  geom_rect(data = rects, aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
            fill = "#D5B77A", colour = "#A87935", alpha = .15) +
  geom_path(data = ellipse, aes(x, y), colour = "#548CAD", linewidth = .9) +
  facet_wrap(~method, nrow = 2) +
  coord_equal() +
  labs(x = "Waist circumference (mm)", y = "Crotch height (mm)") +
  theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(),
        strip.text = element_text(face = "bold"))

stem <- file.path(out_dir, sprintf("ANSUR_Brantley_geometry_%s_rep%02d_K%d", geometry_sample, replicate_show, K))
ggsave(paste0(stem, ".pdf"), p, width = 6, height = 6, bg = "white")
ggsave(paste0(stem, ".png"), p, width = 6, height = 6, dpi = 300, bg = "white")
write.csv(rects, paste0(stem, "_rectangles.csv"), row.names = FALSE)
write.csv(ellipse, paste0(stem, "_HDR.csv"), row.names = FALSE)
write.csv(pts, paste0(stem, "_points.csv"), row.names = FALSE)

# Accommodation and geometric coverage for the displayed replicate.
# Brantley rates use half-open intervals, as in the performance comparison.
cells <- head(reference$cell, K)
U <- a$datasets$uniform_HDR
metrics <- data.frame(
  method = c("Proposed method", "Brantley grid"), sample = geometry_sample, K = K,
  accommodation_pct = 100 * c(mean(sizing_covered(X, C, side)), mean(grid_cells(X)$cell %in% cells)),
  HDR_coverage_pct = 100 * c(mean(sizing_covered(U, C, side)), mean(grid_cells(U)$cell %in% cells))
)
write.csv(metrics, paste0(stem, "_metrics.csv"), row.names = FALSE)
print(metrics, row.names = FALSE)
if (interactive()) print(p)
