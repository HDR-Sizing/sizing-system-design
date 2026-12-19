# Clivus: Supplementary Figure S7 and Table S3.

library(ggplot2)
library(patchwork)
source("SizingSystem_Core.R")

geometry_replicate <- 1L
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)

a <- readRDS("results/simulation_full.rds")
cfg <- a$config
if (length(a$replicates) != cfg$n_replicates) stop("Complete 01_Sizing.R first.")
X <- a$data
hdr <- a$hdr
side <- cfg$cube_side
r <- geometry_replicate
run <- a$replicates[[r]]
K <- run$K_star
if (is.na(K)) stop("No selected sizing system for this replicate.")
sol <- run$solutions[[as.character(K)]]
C <- sol$starts[[sol$best_start]]$centers

# Accommodation is determined in all four dimensions before projection.
covered <- sizing_covered(X, C, side)
status <- factor(ifelse(covered, "Accommodated", "Unaccommodated"),
                 levels = c("Accommodated", "Unaccommodated"))

# Geometry: six two-dimensional projections.
axis_names <- c("Interclinoid length", "Interlacerum length",
                "Intercondylar length", "Intracranial clivus length")
projections <- combn(4L, 2L, simplify = FALSE)
angle <- seq(0, 2*pi, length.out = 361)
unit_circle <- cbind(cos(angle), sin(angle))

# Use the full 4D HDR cutoff for every projection. These are projections of
# the 4D ellipsoid, NOT separate marginal 95% HDRs.
# Keep coordinate limits for each variable identical across its panels.
extent <- sqrt(hdr$q * diag(hdr$scale))
limits <- lapply(seq_len(4L), function(j) {
  lim <- range(X[, j], C[, j] - side[j]/2, C[, j] + side[j]/2,
               hdr$mu[j] - extent[j], hdr$mu[j] + extent[j])
  lim + c(-1, 1) * diff(lim) * .04
})

make_panel <- function(axes) {
  i <- axes[1]
  j <- axes[2]
  ellipse <- sweep(sqrt(hdr$q) * unit_circle %*%
                     chol(hdr$scale[axes, axes, drop = FALSE]),
                   2, hdr$mu[axes], "+")
  ellipse <- data.frame(x = ellipse[, 1], y = ellipse[, 2])
  points <- data.frame(x = X[, i], y = X[, j], status = status)
  # Draw unaccommodated observations last so they remain visible.
  points <- points[order(points$status), ]
  rectangles <- data.frame(xmin = C[, i] - side[i]/2,
                           xmax = C[, i] + side[i]/2,
                           ymin = C[, j] - side[j]/2,
                           ymax = C[, j] + side[j]/2)

  ggplot() +
    geom_rect(data = rectangles,
              aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
              fill = "#E5B75E", colour = "#A87935", alpha = .12,
              linewidth = .30) +
    geom_path(data = ellipse, aes(x, y), colour = "#0072B2", linewidth = .75) +
    geom_point(data = points, aes(x, y, colour = status, shape = status),
               size = 1.65, alpha = .9) +
    scale_colour_manual(values = c("Accommodated" = "#238A70",
                                  "Unaccommodated" = "#D05E4C"), drop = FALSE) +
    scale_shape_manual(values = c("Accommodated" = 16,
                                 "Unaccommodated" = 17), drop = FALSE) +
    coord_fixed(ratio = 1, xlim = limits[[i]], ylim = limits[[j]], expand = FALSE) +
    labs(x = paste0(axis_names[i], " (mm)"),
         y = paste0(axis_names[j], " (mm)"), colour = NULL, shape = NULL) +
    theme_bw(base_size = 10) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(colour = "grey92", linewidth = .25),
          axis.title = element_text(size = 9),
          plot.tag = element_text(face = "bold", size = 11),
          legend.position = "bottom")
}

panels <- lapply(projections, make_panel)
p <- wrap_plots(panels, ncol = 2, nrow = 3, guides = "collect") +
  plot_annotation(tag_levels = "a", tag_prefix = "(", tag_suffix = ")")
p <- p & theme(legend.position = "bottom")

ggsave(file.path(out_dir, "Clivus_supp_geometry.pdf"), p, width = 8.5, height = 11, bg = "white")
ggsave(file.path(out_dir, "Clivus_supp_geometry.png"), p, width = 8.5, height = 11, dpi = 600, bg = "white")
if (interactive()) print(p)

# Physical dimensions are the upper bounds of the fit regions.
S <- sweep(C, 2, side/2, "+")
prototypes <- data.frame(prototype = seq_len(nrow(C)), S, check.names = FALSE)
write.csv(prototypes, file.path(out_dir, "Illustrative_prototypes.csv"), row.names = FALSE)
write.csv(data.frame(replicate = r, K = K, n = nrow(X), accommodated = sum(covered)),
          file.path(out_dir, "Clivus_supp_geometry_configuration.csv"), row.names = FALSE)
print(data.frame(prototype = seq_len(nrow(C)), round(S, 1)), row.names = FALSE)
