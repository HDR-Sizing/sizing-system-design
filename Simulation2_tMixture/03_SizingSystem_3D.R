# Simulation study 2: Estimated HDR and interactive 3D sizing system

library(plotly)
library(htmlwidgets)
source("SizingSystem_Core.R")

separation <- 4
replicate <- 1L
open_browser <- TRUE
n_sample <- 1800L
n_discretization <- 2500L
n_assignment_lines <- 40L

scenario <- paste0("sep_", gsub("\\.", "_", as.character(separation)))
out_dir <- file.path("figures", scenario)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
a <- readRDS(file.path("results", scenario, "simulation_full.rds"))
cfg <- a$config
run <- a$replicates[[replicate]]
hdr <- run$hdr

# Extract the KDE level surface, including nonconvex and disconnected regions.
hdr_mesh3d <- function(hdr) {
  fit <- hdr$fit
  V <- misc3d::computeContour3d(vol = fit$estimate, level = hdr$cutoff,
    x = fit$eval.points[[1]], y = fit$eval.points[[2]], z = fit$eval.points[[3]], mask = NULL)
  if (!is.matrix(V) || nrow(V) == 0L || nrow(V) %% 3L != 0L) stop("No valid KDE HDR surface.")
  list(vertices = V, triangles = matrix(seq_len(nrow(V)) - 1L, ncol = 3, byrow = TRUE))
}

cube_mesh <- function(center, side) {
  h <- rep(side, length.out = 3L)/2
  local <- rbind(c(-1,-1,-1),c(1,-1,-1),c(1,1,-1),c(-1,1,-1),
                 c(-1,-1,1),c(1,-1,1),c(1,1,1),c(-1,1,1))
  V <- sweep(sweep(local, 2, h, "*"), 2, center, "+")
  triangles <- rbind(c(1,2,3),c(1,3,4),c(5,7,6),c(5,8,7),
                     c(1,5,6),c(1,6,2),c(2,6,7),c(2,7,3),
                     c(3,7,8),c(3,8,4),c(4,8,5),c(4,5,1)) - 1L
  edges <- rbind(c(1,2),c(2,3),c(3,4),c(4,1),c(5,6),c(6,7),c(7,8),
                 c(8,5),c(1,5),c(2,6),c(3,7),c(4,8))
  list(vertices = V, triangles = triangles, edges = edges)
}

# Subsampling is for display only; all performance estimates use full samples.
pick_rows <- function(n, max_n, seed) {
  if (n <= max_n) return(seq_len(n))
  set.seed(seed)
  sort(sample.int(n, max_n))
}
# Both views share the same HDR mesh and coordinate system.
mesh <- hdr_mesh3d(hdr)
V_hdr <- mesh$vertices
T_hdr <- mesh$triangles
base_fig <- plot_ly()
base_fig <- add_trace(base_fig, type = "mesh3d", x = V_hdr[,1], y = V_hdr[,2], z = V_hdr[,3],
                      i = T_hdr[,1], j = T_hdr[,2], k = T_hdr[,3], inherit = FALSE,
                      facecolor = rep("#548CAD", nrow(T_hdr)), opacity = .13,
                      name = "Estimated KDE HDR", hoverinfo = "skip")
scene <- list(aspectmode = "data", xaxis = list(title = "X1"),
              yaxis = list(title = "X2"), zaxis = list(title = "X3"))
save_view <- function(fig, filename) {
  html <- file.path(out_dir, paste0(filename, ".html"))
  saveWidget(fig, html, selfcontained = FALSE)
  if (open_browser && interactive()) browseURL(normalizePath(html))
}

# 1. Estimated target region and observations used for KDE fitting.
X_train <- run$train
X_train <- X_train[pick_rows(nrow(X_train), n_sample, 442L), , drop = FALSE]
fig_hdr <- add_trace(base_fig, type = "scatter3d", mode = "markers", inherit = FALSE,
                     x = X_train[,1], y = X_train[,2], z = X_train[,3],
                     marker = list(color = "#278B72", size = 2.2, opacity = .65),
                     name = "Training observations")
fig_hdr <- layout(fig_hdr, title = sprintf("Estimated HDR | separation = %g | replicate = %d", separation, replicate),
                  scene = scene)
save_view(fig_hdr, sprintf("Estimated_HDR_rep%02d", replicate))

# 2. Selected sizing system and independent test observations.
K <- run$K_star
if (is.na(K)) stop("The target coverage was not reached in this replicate.")
sol <- run$solutions[[as.character(K)]]
centers <- sol$starts[[sol$best_start]]$centers
P <- run$discretization
P <- P[pick_rows(nrow(P), n_discretization, 441L), , drop = FALSE]
X <- a$datasets$test
X <- X[pick_rows(nrow(X), n_sample, 442L), , drop = FALSE]
assigned <- sizing_assign(X, centers, cfg$cube_side)
fig <- base_fig
fig <- add_trace(fig, type = "scatter3d", mode = "markers", inherit = FALSE,
                 x = P[,1], y = P[,2], z = P[,3], name = "HDR discretization",
                 marker = list(color = "#775A9B", size = 2.2, opacity = .57), visible = "legendonly")

# Use separate local data for each trace (Plotly evaluates mappings lazily).
add_units <- function(fig, flag) {
  points <- X[assigned$covered == flag, , drop = FALSE]
  colour <- if (flag) "#278B72" else "#CB614B"
  label <- if (flag) "Accommodated units" else "Unaccommodated units"
  add_trace(fig, type = "scatter3d", mode = "markers", inherit = FALSE,
            x = points[,1], y = points[,2], z = points[,3],
            marker = list(size = 2.2, color = colour, opacity = .65), name = label)
}
fig <- add_units(fig, TRUE)
fig <- add_units(fig, FALSE)

# Cube surfaces and wireframes.
cubes <- lapply(seq_len(K), function(k) cube_mesh(centers[k,], cfg$cube_side))
edge_paths <- lapply(cubes, function(cube) {
  do.call(rbind, lapply(seq_len(nrow(cube$edges)), function(i)
    rbind(cube$vertices[cube$edges[i,], ], c(NA, NA, NA))))
})
add_cube <- function(fig, cube, show_legend) {
  V <- cube$vertices
  T <- cube$triangles
  show_legend <- isTRUE(show_legend)
  add_trace(fig, type = "mesh3d", inherit = FALSE, x = V[,1], y = V[,2], z = V[,3],
            i = T[,1], j = T[,2], k = T[,3], facecolor = rep("#BA833A", nrow(T)), opacity = .12,
            flatshading = TRUE, name = "Cube faces", legendgroup = "Faces",
            showlegend = show_legend, hoverinfo = "skip", visible = "legendonly")
}
for (k in seq_len(K)) fig <- add_cube(fig, cubes[[k]], k == 1L)
E <- do.call(rbind, edge_paths)
fig <- add_trace(fig, type = "scatter3d", mode = "lines", inherit = FALSE,
                 x = E[,1], y = E[,2], z = E[,3], line = list(color = "#BA833A", width = 3),
                 name = "Cube edges")
fig <- add_trace(fig, type = "scatter3d", mode = "markers+text", inherit = FALSE,
                 x = centers[,1], y = centers[,2], z = centers[,3],
                 text = paste0("C", seq_len(K)), textposition = "top center",
                 marker = list(color = "#1C2A35", size = 4), name = "Cube centers", visible = "legendonly")

# Distances to the nearest compatible prototype (hidden initially).
good <- which(assigned$covered)
if (length(good) && n_assignment_lines > 0) {
  good <- good[pick_rows(length(good), n_assignment_lines, 443L)]
  L <- do.call(rbind, lapply(good, function(i)
    rbind(X[i,], centers[assigned$assigned[i],], c(NA, NA, NA))))
  fig <- add_trace(fig, type = "scatter3d", mode = "lines", inherit = FALSE,
                   x = L[,1], y = L[,2], z = L[,3], line = list(color = "#9870AD", width = 2),
                   name = "Assignment distances", visible = "legendonly")
}
fig <- layout(fig, title = sprintf("Separation = %g | K = %d | replicate = %d", separation, K, replicate),
              scene = scene, legend = list(groupclick = "togglegroup"))
save_view(fig, sprintf("SizingSystem_rep%02d_K%d", replicate, K))
