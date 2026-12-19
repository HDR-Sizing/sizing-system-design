# Clivus: descriptive statistics and the two synthetic samples.
# Both generators use all 16 measurements in their original order and units.

input_file <- "data/Clivus_16.csv"
out_dir <- "results"
dir.create(out_dir, showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

variables <- c(
  "INTERCLINOID_LENGHT", "INTERCLINOID_CURVE", "SELLAR_FLOOR_LENGHT", "SELLAR_FLOOR_CURVE",
  "INTERLACERUM_LENGHT", "INTERLACERUM_CURVE", "INTERJUGULAR_LENGHT", "INTERJUGULAR_CURVE",
  "INTERHYPOGLOSSAL_LENGHT", "INTERHYPOGLOSSAL_CURVE", "INTERCONDYLAR_LENGHT", "INTERCONDYLAR_CURVE",
  "INTRACRANIAL_CLIVUS_LENGHT", "SAGITTAL_UPPER_CLIVUS_CURVE",
  "SAGITTAL_MIDDLE_CLIVUS_CURVE", "SAGITTAL_LOWER_CLIVUS_CURVE"
)
selected <- c("INTERCLINOID_LENGHT", "INTERLACERUM_LENGHT",
              "INTERCONDYLAR_LENGHT", "INTRACRANIAL_CLIVUS_LENGHT")
X <- read.csv(input_file, check.names = FALSE, colClasses = "numeric")
stopifnot(identical(names(X), variables), all(is.finite(as.matrix(X))))
n_synthetic <- 100000L

# Supplementary Table S2. Lengths are converted to mm; curves retain their units.
lengths <- grep("_LENGHT$", variables, value = TRUE)
descriptive <- do.call(rbind, lapply(c(lengths, setdiff(variables, lengths)), function(v) {
  x <- X[[v]] * if (v %in% lengths) 10 else 1
  z <- (x - mean(x))/sqrt(mean((x - mean(x))^2))
  data.frame(variable = v, unit = if (v %in% lengths) "mm" else "original",
             selected_for_sizing = v %in% selected, mean = round(mean(x), 2),
             sd = round(sd(x), 2), skewness = round(mean(z^3), 3), kurtosis = round(mean(z^4), 3))
}))
# Use the anatomical names and row order of the published table.
descriptive$measurement <- c(
  "Interclinoid length", "Sellar floor length", "Interlacerum length",
  "Interjugular length", "Interhypoglossal length", "Intercondylar length",
  "Intracranial clivus length", "Interclinoid curve", "Sellar floor curve",
  "Interlacerum curve", "Interjugular curve", "Interhypoglossal curve",
  "Intercondylar curve", "Sagittal upper clivus curve",
  "Sagittal middle clivus curve", "Sagittal lower clivus curve"
)
write.csv(descriptive, file.path("figures", "Clivus_descriptives.csv"), row.names = FALSE)

# Display Table S2 with the same labels and decimal precision as in the paper.
table_S2 <- data.frame(
  "Anatomical measurement" = ifelse(descriptive$selected_for_sizing,
                                    paste0(descriptive$measurement, " *"), descriptive$measurement),
  Mean = sprintf("%.2f", descriptive$mean), SD = sprintf("%.2f", descriptive$sd),
  Skewness = sprintf("%.3f", descriptive$skewness), Kurtosis = sprintf("%.3f", descriptive$kurtosis),
  check.names = FALSE
)
cat("\nSupplementary Table S2: Descriptive statistics (n =", nrow(X), ")\n")
print(table_S2, row.names = FALSE)
cat("* Measurements selected for sizing system construction.\n")

# Gaussian copula with automatically selected marginal distributions.
meta <- rsdv::metadata(X)
for (v in variables) meta <- rsdv::set_column_type(meta, v, "numerical")
set.seed(20261118L)
model <- rsdv::gaussian_copula_synthesizer(meta, enforce_min_max = FALSE,
                                          default_distribution = "auto")
model <- rsdv::fit(model, X)
set.seed(20261119L)
rsdv_sample <- as.data.frame(rsdv::sample(model, n = n_synthetic))

# Sequential synthesis: empirical first variable and CART for subsequent variables.
methods <- setNames(c("sample", rep("cart", length(variables)-1L)), variables)
model <- synthpop::syn(X, method = methods, visit.sequence = variables, m = 1, k = n_synthetic,
                       proper = FALSE, smoothing = "", cart.minbucket = 5L,
                       models = TRUE, seed = 20261119L, print.flag = TRUE)
synthpop_sample <- model$syn

# Retain only the four measurements used for performance evaluation.
samples <- lapply(list(rsdv = rsdv_sample, synthpop = synthpop_sample), function(z) {
  z <- as.data.frame(z[, selected, drop = FALSE])
  rownames(z) <- NULL
  z
})
stopifnot(all(sapply(samples, nrow) == n_synthetic),
          all(sapply(samples, function(z) all(is.finite(as.matrix(z))))))
for (nm in names(samples))
  saveRDS(samples[[nm]], file.path(out_dir, paste0("Clivus_", nm, ".rds")))
saveRDS(list(input_md5 = tools::md5sum(input_file), rng_kind = RNGkind(),
             session = sessionInfo()), file.path(out_dir, "synthetic_generation_session.rds"))
cat("Generated", n_synthetic, "profiles for each synthesis method.\n")
