# Did Mplus analyze the same numbers as fmmflow?
#
# The one-class latent profile model has a closed-form solution: the mean and
# the maximum-likelihood variance of every indicator, computed from the
# observed values of that indicator (also with missing data, because the
# model has no covariances). The Mplus estimates of that model are compared
# here with these quantities computed in R from the data files, for every
# data set of the benchmark. Agreement shows that Mplus read the same values,
# in the same columns, with the missing-value code handled as intended.
#
# Usage, from the repository root: Rscript validation/24_check_data_identity.R [repo = "."]

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
source(file.path(repo, "validation", "R", "mplus_run.R"))
y <- paste0("y", 1:6)
col_names <- c("id", y, "tclass")
files <- c(easy = file.path(repo, "inst", "extdata", "fmm_demo.dat"),
           vapply(c("moderate", "missing", "varying", "nonnormal", "factor"), function(cn) {
             file.path(repo, "validation", "data", paste0(cn, ".dat"))
           }, character(1)))
worst <- 0
for (cn in names(files)) {
  d <- utils::read.table(files[[cn]], col.names = col_names, na.strings = "-999")[y]
  m_r <- colMeans(d, na.rm = TRUE)
  v_r <- vapply(d, function(v) mean((v - mean(v, na.rm = TRUE))^2, na.rm = TRUE), numeric(1))
  out <- file.path(repo, "validation", "mplus-9.1.1", cn, "lpa_var_k1_ml", "lpa_var_k1_ml.out")
  res <- parse_mplus_results(out)
  m_m <- res$est[res$section == "Means"][match(toupper(y), res$param[res$section == "Means"])]
  v_m <- res$est[res$section == "Variances"][match(toupper(y), res$param[res$section == "Variances"])]
  gap <- max(abs(m_r - m_m), abs(v_r - v_m))
  worst <- max(worst, gap)
  cat(sprintf("%-10s N = %4d, missing %4.1f%%: largest difference in a mean or variance %.5f\n",
              cn, nrow(d), 100 * mean(is.na(d)), gap))
}
# Mplus prints three decimals
cat(if (worst <= 0.00051) "All data sets agree at the precision Mplus prints.\n"
    else "DIFFERENCES beyond rounding: check the data files.\n")
if (worst > 0.00051) quit(status = 1L)
