# What the benchmark's own reader (validation/R/mplus_run.R) extracts from
# every Mplus output of the grid, written to two flat files so that it can be
# compared with an independent reading of the same outputs
# (validation/23_check_outputs.py).
#
# Usage, from the repository root:
#   Rscript validation/22_dump_parsed_outputs.R [repo = "."]

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
source(file.path(repo, "validation", "R", "mplus_run.R"))
root <- file.path(repo, "validation", "mplus-9.1.1")
conditions <- c("easy", "moderate", "missing", "varying", "nonnormal", "factor")
files <- unlist(lapply(conditions, function(cn) {
  Sys.glob(file.path(root, cn, "*", "*.out"))
}))
stopifnot(length(files) > 0L)

scalars <- do.call(rbind, lapply(files, function(f) {
  p <- parse_mplus_out(f)
  data.frame(
    file = sub(paste0(root, "/"), "", f, fixed = TRUE),
    ll = p$ll, npar = p$npar, scaling = p$scaling, aic = p$aic, bic = p$bic, abic = p$abic,
    entropy = p$entropy, props = paste(formatC(p$props, format = "f", digits = 5), collapse = " "),
    n_final_ll = length(p$final_ll),
    best_final_ll = if (length(p$final_ll)) max(p$final_ll) else NA_real_,
    n_best = p$n_best, replicated = p$replicated, not_terminated = p$not_terminated,
    npd = p$npd, negative_variance = p$negative_variance, se_warning = p$se_warning,
    fixed_to_avoid_singularity = p$fixed_to_avoid_singularity, input_error = p$input_error,
    stringsAsFactors = FALSE)
}))
params <- do.call(rbind, lapply(files, function(f) {
  r <- parse_mplus_results(f)
  if (is.null(r)) return(NULL)
  cbind(file = sub(paste0(root, "/"), "", f, fixed = TRUE), row = seq_len(nrow(r)), r,
        stringsAsFactors = FALSE)
}))
out <- file.path(repo, "validation", "results")
utils::write.csv(scalars, file.path(out, "mplus_parsed_scalars.csv"), row.names = FALSE)
utils::write.csv(params, file.path(out, "mplus_parsed_parameters.csv"), row.names = FALSE)
cat(length(files), "outputs;", nrow(params), "parameter rows written to validation/results\n")
