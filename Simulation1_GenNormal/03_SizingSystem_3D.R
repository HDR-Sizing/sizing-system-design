# Simulation study 1: Interactive 3D sizing system

library(plotly)
library(htmlwidgets)
source("SizingSystem_Core.R")

p <- 0.75
replicate <- 1L
open_browser <- TRUE
n_sample <- 1800L
n_discretization <- 2500L
n_assignment_lines <- 40L

out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)
a <- readRDS(file.path("results", paste0("p", p), "simulation_full.rds"))
hdr <- a$hdr
cfg <- a$config
run <- a$replicates[[replicate]]
K <- run$K_star
if (is.na(K)) stop("The target coverage was not reached in this replicate.")
sol <- run$solutions[[as.character(K)]]
centers <- sol$starts[[sol$best_start]]$centers

# Analytic HDR surface and cubical fit regions.
hdr_mesh3d <- function(hdr, n_lon = 96L, n_lat = 48L) {
  longitude <- (0:(n_lon - 1L)) * 2*pi/n_lon
  latitude <- (1:(n_lat - 1L))*pi/n_lat
  rings <- do.call(rbind, lapply(latitude, function(phi)
    cbind(sin(phi)*cos(longitude), sin(phi)*sin(longitude),
          rep(cos(phi), n_lon))))
  sphere <- rbind(c(0,0,1), rings, c(0,0,-1))
  sphere[abs(sphere) < 1e-14] <- 0
  U <- sign(sphere)*abs(sphere)^(2/hdr$p)
  V <- sweep((hdr$radius*U) %*% t(hdr$L), 2, hdr$mu, "+")
  j <- 0:(n_lon - 1L); jnext <- (j+1L) %% n_lon
  faces <- cbind(rep(1L,n_lon), 2L+j, 2L+jnext)
  for (r in 0:(n_lat - 3L)) {
    aa <- 2L + r*n_lon + j; bb <- 2L + r*n_lon + jnext
    cc <- aa + n_lon; dd <- bb + n_lon
    faces <- rbind(faces, cbind(aa, cc, bb), cbind(bb, cc, dd))
  }
  last <- 2L + (n_lat - 2L)*n_lon
  faces <- rbind(faces, cbind(last+j, rep(nrow(V), n_lon), last+jnext))
  list(vertices = V, triangles = faces - 1L)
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
P <- run$discretization
P <- P[pick_rows(nrow(P), n_discretization, 441L), , drop = FALSE]
X <- a$datasets$test
X <- X[pick_rows(nrow(X), n_sample, 442L), , drop = FALSE]
assigned <- sizing_assign(X, centers, cfg$side)
mesh <- hdr_mesh3d(hdr)
V <- mesh$vertices
T <- mesh$triangles
fig <- plot_ly()
fig <- add_trace(fig, type = "mesh3d", x = V[,1], y = V[,2], z = V[,3],
                 i = T[,1], j = T[,2], k = T[,3], inherit = FALSE,
                 facecolor = rep("#548CAD", nrow(T)), opacity = .13, name = "Analytic HDR", hoverinfo = "skip")
fig <- add_trace(fig, type = "scatter3d", mode = "markers", inherit = FALSE,
                 x = P[,1], y = P[,2], z = P[,3], name = "HDR discretization",
                 marker = list(color = "#775A9B", size = 2.2, opacity = .57), visible = "legendonly")

for (flag in c(TRUE, FALSE)) {
  idx <- which(assigned$covered == flag)
  fig <- add_trace(fig, type = "scatter3d", mode = "markers", inherit = FALSE,
                   x = X[idx,1], y = X[idx,2], z = X[idx,3],
                   marker = list(size = 2.2, color = if (flag) "#278B72" else "#CB614B", opacity = .65),
                   name = if (flag) "Accommodated units" else "Unaccommodated units")
}

# Cube surfaces and wireframes.
cubes <- lapply(seq_len(K), function(k) cube_mesh(centers[k,], cfg$side))
edge_paths <- lapply(cubes, function(cube) {
  do.call(rbind, lapply(seq_len(nrow(cube$edges)), function(i)
    rbind(cube$vertices[cube$edges[i,], ], c(NA, NA, NA))))
})
for (k in seq_len(K)) {
  cube <- cubes[[k]]
  V <- cube$vertices
  T <- cube$triangles
  fig <- add_trace(fig, type = "mesh3d", inherit = FALSE, x = V[,1], y = V[,2], z = V[,3],
                   i = T[,1], j = T[,2], k = T[,3], facecolor = rep("#BA833A", nrow(T)), opacity = .12,
                   flatshading = TRUE, name = "Cube faces", legendgroup = "Faces",
                   showlegend = k == 1L, hoverinfo = "skip", visible = "legendonly")
}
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
fig <- layout(fig, title = sprintf("p = %g | K = %d | replicate = %d", p, K, replicate),
              scene = list(aspectmode = "data", xaxis = list(title = "X1"),
                           yaxis = list(title = "X2"), zaxis = list(title = "X3")),
              legend = list(groupclick = "togglegroup"))

# Save the interactive figure and open it in the browser.
filename <- file.path(out_dir, sprintf("SizingSystem_p%g_rep%02d_K%d", p, replicate, K))
html <- paste0(filename, ".html")
saveWidget(fig, html, selfcontained = FALSE)
if (open_browser && interactive()) browseURL(normalizePath(html))
