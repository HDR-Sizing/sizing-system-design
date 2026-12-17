# Supplementary figure: Four analytic HDRs on the same spatial scale

options(rgl.useNULL = FALSE)
library(rgl)
library(magick)
source("GenNormal_HDR.R")

p_values <- c(0.75, 1, 2, 4)
cfg <- list(gamma = 0.95, mu = c(0, 0, 0),
            Sigma = matrix(c(1, .5, .7, .5, 1, .3, .7, .3, 1), 3, byrow = TRUE))
out_dir <- "figures"
dir.create(out_dir, showWarnings = FALSE)
window_size <- 900L
panel_padding <- 12L
label_height <- 65L
label_size <- 42L
outer_padding <- 12L

build_hdr_mesh <- function(hdr, n_lon = 180L, n_lat = 90L) {
  longitude <- seq(0, 2 * pi, length.out = n_lon + 1L)
  latitude <- seq(0, pi, length.out = n_lat + 1L)

  sphere <- expand.grid(longitude = longitude, latitude = latitude)
  x <- sin(sphere$latitude) * cos(sphere$longitude)
  y <- sin(sphere$latitude) * sin(sphere$longitude)
  z <- cos(sphere$latitude)
  unit_sphere <- cbind(x, y, z)
  unit_sphere[abs(unit_sphere) < 1e-14] <- 0

  lp_surface <- sign(unit_sphere) * abs(unit_sphere)^(2 / hdr$p)
  transformed <- sweep((hdr$radius * lp_surface) %*% t(hdr$L), 2, hdr$mu, "+")

  x_mat <- matrix(transformed[, 1], nrow = n_lon + 1L, ncol = n_lat + 1L)
  y_mat <- matrix(transformed[, 2], nrow = n_lon + 1L, ncol = n_lat + 1L)
  z_mat <- matrix(transformed[, 3], nrow = n_lon + 1L, ncol = n_lat + 1L)

  list(x = x_mat, y = y_mat, z = z_mat)
}

# Common spatial limits and orthographic view for all four surfaces.
hdr_list <- lapply(p_values, function(p) make_hdr(c(cfg, list(p = p))))
limits <- range(unlist(lapply(hdr_list, function(h) c(h$box$lower, h$box$upper))))
limits <- limits + c(-1, 1) * diff(limits) * .04

render_hdr <- function(hdr) {
  mesh <- build_hdr_mesh(hdr, n_lon = 240L, n_lat = 120L)
  rgl::open3d(useNULL = FALSE)
  on.exit(rgl::close3d())
  rgl::par3d(windowRect = c(30, 30, 30 + window_size, 30 + window_size))
  rgl::bg3d(color = "white")
  # Invisible points set a common bounding box.
  rgl::points3d(rbind(rep(limits[1], 3), rep(limits[2], 3)), alpha = 0)
  rgl::surface3d(mesh$x, mesh$y, mesh$z, color = "#4F86B8", alpha = 1,
                 lit = TRUE, smooth = hdr$p != 1, specular = "#B0C4D8",
                 shininess = 25, front = "fill", back = "fill")
  rgl::aspect3d(1, 1, 1)
  rgl::clear3d(type = "lights")
  rgl::light3d(theta = 35, phi = 40, viewpoint.rel = TRUE,
               ambient = "#555555", diffuse = "white", specular = "white")
  rgl::light3d(theta = 220, phi = 15, viewpoint.rel = TRUE,
               ambient = "black", diffuse = "#A5B9CF", specular = "black")
  rgl::view3d(theta = 35, phi = 25, zoom = .85, fov = 0)
  file <- tempfile(fileext = ".png")
  on.exit(unlink(file), add = TRUE)
  rgl::rgl.snapshot(file, fmt = "png")
  image_read(file)
}
images <- lapply(hdr_list, render_hdr)
info <- do.call(rbind, lapply(images, image_info))
stopifnot(length(unique(info$width)) == 1, length(unique(info$height)) == 1)

# Crop white margins without rescaling the surfaces, then use a common canvas.
cropped <- lapply(images, function(img) image_trim(img, fuzz = 2))
info <- do.call(rbind, lapply(cropped, image_info))
width <- max(info$width) + 2L * panel_padding
height <- max(info$height) + 2L * panel_padding
# Preserve the original compact 2 x 2 layout (width / height approximately 1.08).
height <- max(height, ceiling((width + outer_padding)/1.08 - label_height - outer_padding))
width <- max(width, ceiling(1.08 * (height + label_height + outer_padding) - outer_padding))

make_panel <- function(i) {
  body <- image_extent(cropped[[i]], sprintf("%dx%d", width, height), gravity = "center", color = "white")
  header <- image_blank(width, label_height, color = "white")
  header <- image_annotate(header, sprintf("(%s) p = %g", letters[i], p_values[i]),
                           gravity = "center", size = label_size, weight = 700, color = "#202020")
  image_append(c(header, body), stack = TRUE)
}
panels <- lapply(seq_along(p_values), make_panel)
row1 <- image_append(c(panels[[1]], panels[[2]]))
row2 <- image_append(c(panels[[3]], panels[[4]]))
figure <- image_append(c(row1, row2), stack = TRUE)
figure <- image_border(figure, "white", geometry = sprintf("%dx%d", outer_padding, outer_padding))
image_write(figure, file.path(out_dir, "HDR_geometry.png"), format = "png", density = "300x300")

# Embed the same high-resolution raster in a PDF without resizing the panels.
info <- image_info(figure)
pdf(file.path(out_dir, "HDR_geometry.pdf"), width = info$width/300, height = info$height/300)
grid::grid.raster(as.raster(figure), interpolate = FALSE)
dev.off()
if (interactive()) print(figure)
