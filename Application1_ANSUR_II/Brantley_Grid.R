# Brantley (2020), Table 1 and Attachment 2.
# Base cell: waist 36-39 in, crotch height 32-34 in (inseam + 2 in).
# The half-open intervals assign each subject to exactly one cell.

grid_cells <- function(X) {
  ij <- floor(sweep(sweep(10 * X, 2, c(36, 32) * 254, "-"),
                    2, c(3, 2) * 254, "/"))
  data.frame(i = ij[, 1], j = ij[, 2], cell = paste(ij[, 1], ij[, 2], sep = ":"))
}

rank_grid <- function(X) {
  z <- grid_cells(X)
  tab <- aggregate(rep(1L, nrow(z)), z, sum)
  names(tab)[4] <- "n"
  tab <- tab[order(-tab$n, tab$i, tab$j), ]
  tab$rank <- seq_len(nrow(tab))
  tab$waistcircumference <- (37.5 + 3 * tab$i) * 25.4
  tab$crotchheight <- (33 + 2 * tab$j) * 25.4
  rownames(tab) <- NULL
  tab
}

# Published full-sample accommodation percentages (rounded, no interpolation).
brantley_published <- function() {
  pct <- c(10.9, 20.0, 28.1, 34.9, 41.1, 47.2, 52.4, 57.5, 62.5, 66.9,
           70.8, 74.4, 77.9, 81.1, 82.9, 84.6, 86.1, 87.5, 88.8, 90.0,
           91.1, 92.0, 93.0, 93.9, 94.9, 95.5, 96.2, 96.7, 97.2, 97.6,
           97.8, 98.1, 98.3, 98.4, 98.6, 98.8, 98.9, 99.1, 99.2, 99.3,
           99.4, 99.5, 99.6, 99.7, 99.7, 99.8, 99.8, 99.9, 99.9, 99.9,
           99.9, 100.0, 100.0, 100.0)
  data.frame(K = seq_along(pct), published_pct = pct)
}
