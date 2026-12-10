# Benchmark grid, part 2: compare the Mplus and fmmflow solutions saved by
# 20_grid.R and write the tables.
#
# For every model: parameter count and loglikelihood. For every model that
# both programs report as replicated and proper ("comparable"): class
# proportions, implied class means and covariance matrices, entropy, the
# scaling correction factor, parameter estimates, standard errors (Mplus
# ESTIMATOR = ML against fmmflow's maximum-likelihood ones, ESTIMATOR = MLR
# against fmmflow's robust ones), and the casewise posterior probabilities.
#
# Comparable means: in Mplus, the best loglikelihood replicated, no warning
# about a non-positive-definite matrix, untrustworthy standard errors, or a
# parameter fixed to avoid singularity, and no negative variance estimate
# (Mplus does not bound variances); in fmmflow, the `converged`,
# `replicated`, and `admissible` flags.
#
# Usage, from the repository root:  Rscript validation/21_grid_report.R [repo = "."]
# Writes validation/results/grid.csv (one row per model) and
# validation/results/grid_summary.csv (one row per condition).

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
for (h in file.path(repo, "validation", "R",
                    c("mplus_syntax.R", "mplus_run.R", "compare.R"))) source(h)

raw <- readRDS(file.path(repo, "validation", "results", "grid_raw.rds"))
mp <- raw$mplus
mplus_tasks <- raw$mplus_tasks
conditions <- raw$conditions
# The raw file holds the paths of the data files and of the Mplus outputs
# relative to the root of the repository; they are resolved against this copy
# of it, so that the report can be written wherever the repository is.
here <- function(p) ifelse(is.na(p), p, file.path(repo, p))
conditions$file <- here(conditions$file)
mp <- lapply(mp, function(m) {
  for (what in intersect(c("out", "cprob"), names(m))) m[[what]] <- here(m[[what]])
  m
})
specs <- raw$specs
y <- raw$y

fm_all <- unlist(raw$fmmflow, recursive = FALSE)
fm_key <- vapply(fm_all, function(z) paste(z$condition, z$model, z$residuals, z$k),
                 character(1))
mp_key <- paste(mplus_tasks$condition, mplus_tasks$model, mplus_tasks$residuals,
                mplus_tasks$k, mplus_tasks$estimator)
ids <- lapply(stats::setNames(conditions$file, conditions$condition), function(f) {
  utils::read.table(f, col.names = raw$col_names, na.strings = "-999")$id
})

rows <- merge(merge(conditions["condition"], specs), data.frame(k = raw$classes))
res <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
  key <- paste(rows$condition[i], rows$model[i], rows$residuals[i], rows$k[i])
  f <- fm_all[[match(key, fm_key)]]
  m <- mp[[match(paste(key, "MLR"), mp_key)]]
  m_ml <- mp[[match(paste(key, "ML"), mp_key)]]
  # the raw results may predate a parser fix: read the warnings again
  again <- c("npd", "negative_variance", "se_warning", "not_terminated",
             "fixed_to_avoid_singularity", "replicated", "n_obs")
  m[again] <- parse_mplus_out(m$out)[again]
  proper <- !m$not_terminated && !m$se_warning && !m$fixed_to_avoid_singularity &&
    !m$npd && !m$negative_variance && !m$input_error && !is.na(m$ll)
  base <- data.frame(
    rows[i, ], npar_spec = preset_npar(preset_spec(rows$model[i], rows$residuals[i]),
                                       length(y), rows$k[i]),
    n_mplus = m$n_obs, n_fmmflow = f$n %||% NA_integer_,
    npar_mplus = m$npar, npar_fmmflow = f$npar,
    ll_mplus = m$ll, ll_fmmflow = round(f$ll, 6L),
    d_ll = round(f$ll - m$ll, 4L),
    # compared at the precision Mplus prints, from the unrounded value
    same_ll_3dp = !is.na(m$ll) && abs(round(f$ll, 3L) - m$ll) < 5e-4,
    mplus_best_of_final = m$n_best, fmmflow_reps = f$reps,
    mplus_replicated = !isFALSE(m$replicated), mplus_proper = proper,
    fmmflow_converged = isTRUE(f$converged), fmmflow_replicated = isTRUE(f$replicated),
    fmmflow_admissible = isTRUE(f$admissible),
    d_scaling = if (is.na(m$scaling) || is.na(f$scaling)) NA_real_ else
      round(f$scaling - m$scaling, 4L),
    fmmflow_condition_number = f$condition_number %||% NA_real_,
    mplus_not_terminated = m$not_terminated || is.na(m$ll),
    mplus_improper = m$npd || m$negative_variance || m$fixed_to_avoid_singularity,
    mplus_se_warning = m$se_warning,
    mplus_flags = paste(c(
      if (isFALSE(m$replicated)) "not replicated",
      if (m$not_terminated) "did not terminate",
      if (m$npd) "non-positive-definite matrix",
      if (m$negative_variance) "negative variance",
      if (m$se_warning) "SE warning",
      if (m$fixed_to_avoid_singularity) "parameter fixed",
      if (m$input_error) "input error"), collapse = "; "),
    fmmflow_note = if (is.na(f$note %||% NA)) "" else as.character(f$note),
    secs_fmmflow = round(f$secs, 1L), stringsAsFactors = FALSE)
  base$comparable <- base$mplus_replicated && base$mplus_proper && base$fmmflow_converged &&
    base$fmmflow_replicated && base$fmmflow_admissible
  blank <- compare_pair(list(k = -1L), m$out)
  cmp <- tryCatch(compare_pair(f, m$out, m$cprob, y, ids[[rows$condition[i]]], "MLR"),
                  error = function(e) blank)
  cmp_ml <- tryCatch(compare_pair(f, m_ml$out, NULL, y, NULL, "ML"),
                     error = function(e) blank)
  names(cmp)[names(cmp) %in% c("max_d_se", "max_rel_d_se")] <-
    c("max_d_se_robust", "max_rel_d_se_robust")
  cmp$max_d_se_ml <- cmp_ml$max_d_se
  cmp$max_rel_d_se_ml <- cmp_ml$max_rel_d_se
  cmp$ll_mplus_ml <- m_ml$ll
  cbind(base, cmp)
}))
res <- res[order(match(res$condition, conditions$condition),
                 match(paste(res$model, res$residuals), paste(specs$model, specs$residuals)),
                 res$k), ]
rownames(res) <- NULL

# Both programs must have analyzed the same number of observations.
wrong_n <- which(!is.na(res$n_mplus) & !is.na(res$n_fmmflow) & res$n_mplus != res$n_fmmflow)
if (length(wrong_n)) {
  stop("Different numbers of observations in Mplus and fmmflow for: ",
       paste(sprintf("%s %s %s k = %d (%d and %d)", res$condition[wrong_n], res$model[wrong_n],
                     res$residuals[wrong_n], res$k[wrong_n], res$n_mplus[wrong_n],
                     res$n_fmmflow[wrong_n]), collapse = "; "), call. = FALSE)
}

# With one class the eight specifications are two models: the residual
# variances have no classes to differ between, and the factor presets have
# nothing left to differ in. The first row of each is kept as the model; the
# others repeat it and are left out of every count below.
res$distinct <- res$k > 1L |
  !duplicated(paste(res$condition, res$model != "lpa", res$k))
one_class <- res[res$k == 1L, ]
spread <- tapply(one_class$ll_fmmflow, paste(one_class$condition, one_class$model != "lpa"),
                 function(v) diff(range(v)))
stopifnot(all(spread < 1e-4))

utils::write.csv(res, file.path(repo, "validation", "results", "grid.csv"),
                 row.names = FALSE)

# --- report ------------------------------------------------------------------
options(width = 250)
cat("Mplus", mp[[1L]]$version, "vs fmmflow", raw$fmmflow_version, "| fitted", raw$date,
    "|", raw$starts[1L], "/", raw$starts[2L], "starts |", raw$workers, "processes\n")
cat(sprintf(paste0("fmmflow: %d model fits in %.1f min; %d distinct models (with one class ",
                   "the eight specifications are two models)\n"),
            nrow(res), raw$fmmflow_minutes, sum(res$distinct)))
dd <- res[res$distinct, ]
worst <- function(x) if (all(is.na(x))) NA_real_ else max(abs(x), na.rm = TRUE)
# Counts refer to distinct models. Discrepancies are the largest over the
# comparable models with the same loglikelihood (two solutions that differ
# in loglikelihood are different solutions, and are listed separately); the
# columns starting with n_ give the number of models behind each maximum.
summarize <- function(d) {
  cc <- d[d$comparable, ]
  same <- cc[cc$same_ll_3dp, ]
  data.frame(
    models = nrow(d), npar_equal = sum(d$npar_mplus == d$npar_fmmflow, na.rm = TRUE),
    comparable = nrow(cc), same_ll = nrow(same),
    max_d_prop = worst(same$max_d_prop), max_d_mean = worst(same$max_d_mean),
    max_d_cov = worst(same$max_d_cov), max_d_entropy = worst(same$d_entropy),
    max_d_scaling = worst(same$d_scaling),
    n_est = sum(!is.na(same$max_d_est)), max_d_est = worst(same$max_d_est),
    max_d_se_ml = worst(same$max_d_se_ml), max_rel_d_se_ml = worst(same$max_rel_d_se_ml),
    max_d_se_robust = worst(same$max_d_se_robust),
    max_rel_d_se_robust = worst(same$max_rel_d_se_robust),
    n_posterior = sum(!is.na(same$max_d_posterior)),
    max_d_posterior = worst(same$max_d_posterior),
    min_modal_agreement = if (all(is.na(same$modal_agreement))) NA_real_ else
      min(same$modal_agreement, na.rm = TRUE))
}
summ <- do.call(rbind, lapply(split(dd, factor(dd$condition, conditions$condition)),
                              summarize))
summ <- rbind(summ, all = summarize(dd), mixtures = summarize(dd[dd$k > 1L, ]))
summ <- cbind(condition = rownames(summ), summ)
rownames(summ) <- NULL
utils::write.csv(summ, file.path(repo, "validation", "results", "grid_summary.csv"),
                 row.names = FALSE)
cat("\nBy condition, distinct models (discrepancies: largest over the comparable models",
    "with the same loglikelihood):\n")
print(summ, row.names = FALSE, digits = 3)

by_spec <- do.call(rbind, lapply(split(dd, factor(paste(dd$model, dd$residuals),
                                                  paste(specs$model, specs$residuals))),
                                 summarize))
cat("\nBy specification (one-class models are counted under the first specification that",
    "contains them):\n")
print(cbind(specification = rownames(by_spec), by_spec)[
  c("specification", "models", "comparable", "same_ll", "n_est", "max_d_est",
    "max_rel_d_se_ml", "max_rel_d_se_robust", "max_d_scaling", "max_d_posterior")],
  row.names = FALSE, digits = 3)
mix <- dd[dd$k > 1L, ]
cat("\nMixtures (k >= 2) by specification and number of classes: comparable / models\n")
print(table(paste(mix$model, mix$residuals), mix$k, mix$comparable)[, , "TRUE", drop = TRUE])

cat("\nComparable models whose loglikelihood differs at three decimals:\n")
print(dd[dd$comparable & !dd$same_ll_3dp,
         c("condition", "model", "residuals", "k", "ll_mplus", "ll_fmmflow", "d_ll",
           "mplus_best_of_final", "fmmflow_reps")], row.names = FALSE)

# The comparable set depends on fmmflow's own flags. Independently of them:
# wherever Mplus reports a replicated, proper solution, does fmmflow reach
# its loglikelihood?
ref <- mix[mix$mplus_replicated & mix$mplus_proper, ]
cat(sprintf(paste0("\nMixtures for which Mplus reports a replicated and proper solution: %d. ",
                   "fmmflow loglikelihood identical at three decimals in %d, lower in %d, ",
                   "higher in %d.\n"),
            nrow(ref), sum(ref$same_ll_3dp), sum(!ref$same_ll_3dp & ref$d_ll < 0),
            sum(!ref$same_ll_3dp & ref$d_ll > 0)))
print(ref[!ref$same_ll_3dp,
          c("condition", "model", "residuals", "k", "ll_mplus", "ll_fmmflow", "d_ll",
            "fmmflow_reps", "fmmflow_converged", "fmmflow_replicated", "fmmflow_admissible",
            "comparable")], row.names = FALSE)

cat("\nDistinct models that are not comparable, by what each program reports:\n")
nc <- dd[!dd$comparable, ]
nc$mplus_state <- ifelse(nc$mplus_not_terminated, "did not terminate",
                  ifelse(nc$mplus_improper, "negative variance or non-positive-definite",
                  ifelse(nc$mplus_se_warning, "standard-error warning",
                  ifelse(!nc$mplus_replicated, "not replicated", "replicated and proper"))))
nc$fmmflow_state <- ifelse(!nc$fmmflow_admissible, "inadmissible",
                    ifelse(!nc$fmmflow_replicated, "not replicated",
                    ifelse(!nc$fmmflow_converged, "not converged",
                           "converged, replicated, admissible")))
print(table(Mplus = nc$mplus_state, fmmflow = nc$fmmflow_state))
cat(sprintf("Of the %d, %d have more classes than the population that generated the data.\n",
            nrow(nc), sum(nc$k > ifelse(nc$condition == "factor", 2L, 3L))))
reason <- function(i) {
  r <- character(0)
  if (!nc$mplus_replicated[i] || !nc$mplus_proper[i]) r <- c(r, paste("Mplus:", nc$mplus_flags[i]))
  if (!nc$fmmflow_converged[i] || !nc$fmmflow_replicated[i] || !nc$fmmflow_admissible[i]) {
    r <- c(r, paste("fmmflow:", substr(nc$fmmflow_note[i], 1L, 90L)))
  }
  paste(r, collapse = " | ")
}
nc$reason <- vapply(seq_len(nrow(nc)), reason, character(1))
cat("\n")
print(nc[c("condition", "model", "residuals", "k", "d_ll", "reason")], row.names = FALSE,
      right = FALSE)
cat(sprintf(paste0("\nTotal: %d model fits, %d distinct models. Comparable: %d; of these, ",
                   "identical loglikelihood at three decimals: %d.\nMixtures only: %d models, ",
                   "%d comparable, %d with identical loglikelihood.\n"),
            nrow(res), nrow(dd), sum(dd$comparable), sum(dd$comparable & dd$same_ll_3dp),
            nrow(mix), sum(mix$comparable), sum(mix$comparable & mix$same_ll_3dp)))
