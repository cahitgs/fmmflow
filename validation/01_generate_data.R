# Benchmark data sets: one realization from each of five populations, in
# addition to the easy condition shipped with the package
# (inst/extdata/fmm_demo.dat). Every population has six indicators and one
# common factor; the complete generating parameters are written next to
# the data.
#
#   easy        three well-separated classes of equal size, crossing
#               profiles (the shipped file; not regenerated here)
#   moderate    the same structure with class differences shrunk to 35%
#               and proportions .55/.30/.15 (entropy about .68 at the
#               generating values)
#   missing     the moderate data with 10% of the values deleted
#               completely at random
#   varying     class-specific loadings and residual variances
#               (an fmm4 population), proportions .45/.35/.20
#   nonnormal   the moderate population with skewed factor and residuals
#               (standardized chi-square, 4 df)
#   factor      two classes that differ only in the mean and variance of
#               the factor (an fmm2 population), proportions .65/.35
#
# Usage, from the repository root:  Rscript validation/01_generate_data.R [repo = "."]

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
pkgload::load_all(repo, quiet = TRUE)

out_dir <- file.path(repo, "validation", "data")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

tutorial_nu <- rbind(c(5.5, 5.2, 4.0, 3.0, 2.2, 2.0),
                     c(3.7, 3.9, 3.8, 4.0, 3.8, 3.9),
                     c(2.2, 2.0, 3.2, 4.2, 5.4, 5.6))
shrink <- function(nu, by) {
  centre <- colMeans(nu)
  sweep(sweep(nu, 2, centre) * by, 2, centre, "+")
}
skewed <- function(n) (stats::rchisq(n, 4) - 4) / sqrt(8)

conditions <- list(
  moderate = list(n = 800, seed = 20261101, props = c(0.55, 0.30, 0.15),
                  intercepts = shrink(tutorial_nu, 0.35)),
  missing = list(n = 800, seed = 20261101, props = c(0.55, 0.30, 0.15),
                 intercepts = shrink(tutorial_nu, 0.35), missing = 0.10),
  varying = list(n = 900, seed = 20261102, props = c(0.45, 0.35, 0.20),
                 intercepts = shrink(tutorial_nu, 0.45),
                 loadings = rbind(c(0.85, 0.80, 0.75, 0.70, 0.80, 0.75),
                                  c(0.45, 0.50, 0.40, 0.55, 0.45, 0.50),
                                  c(0.70, 0.30, 0.75, 0.35, 0.70, 0.30)),
                 resid_sd = rbind(rep(0.50, 6), rep(0.70, 6),
                                  c(0.45, 0.65, 0.45, 0.65, 0.45, 0.65))),
  nonnormal = list(n = 800, seed = 20261103, props = c(0.55, 0.30, 0.15),
                   intercepts = shrink(tutorial_nu, 0.35), rdist = skewed),
  factor = list(n = 1000, seed = 20261104, props = c(0.65, 0.35),
                intercepts = rep(3.5, 6), factor_mean = c(0, 2.5),
                factor_sd = c(1, 0.6))
)

index <- list()
for (nm in names(conditions)) {
  d <- do.call(simulate_fmm, conditions[[nm]])
  y <- paste0("y", 1:6)
  # Mplus reads a plain numeric file; -999 marks a missing value
  utils::write.table(d[c("id", y, "class")], file.path(out_dir, paste0(nm, ".dat")),
                     row.names = FALSE, col.names = FALSE, na = "-999")
  pop <- attr(d, "population")
  pop$n <- nrow(d)
  pop$seed <- conditions[[nm]]$seed
  pop$distribution <- if (is.null(conditions[[nm]]$rdist)) "normal" else
    "standardized chi-square with 4 df (factor and residuals)"
  saveRDS(pop, file.path(out_dir, paste0(nm, "_population.rds")))
  index[[nm]] <- data.frame(
    condition = nm, n = nrow(d), classes = length(pop$props),
    proportions = paste(pop$props, collapse = "/"),
    observed_class_counts = paste(table(d$class), collapse = "/"),
    missing_share = round(mean(is.na(d[y])), 3),
    distribution = pop$distribution, seed = pop$seed, stringsAsFactors = FALSE)
}
# the shipped easy condition, for the record
easy <- utils::read.table(file.path(repo, "inst", "extdata", "fmm_demo.dat"),
                          col.names = c("id", paste0("y", 1:6), "trueclass"))
index <- c(list(easy = data.frame(
  condition = "easy", n = nrow(easy), classes = 3L, proportions = "0.35/0.33/0.32",
  observed_class_counts = paste(table(easy$trueclass), collapse = "/"),
  missing_share = 0, distribution = "normal", seed = NA_integer_,
  stringsAsFactors = FALSE)), index)
index <- do.call(rbind, index)
rownames(index) <- NULL
utils::write.csv(index, file.path(out_dir, "conditions.csv"), row.names = FALSE)
print(index)
