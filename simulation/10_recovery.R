# Monte Carlo study 1: parameter recovery and calibration of the standard
# errors. Independent of any other software: the estimates and both sets of
# standard errors (maximum likelihood and robust) are judged against the
# generating values.
#
# Eleven cells. Six populations (the benchmark conditions of
# validation/01_generate_data.R, plus a small-sample version of the
# moderate one); the five whose residual variances do not differ between
# classes are analyzed twice, with class-specific residual variances (the
# default of the fma preset, a correct but larger model) and with equal
# ones (the generating structure; cells ending in "_eq"). In every
# replication a data set is generated, the model is fitted, the classes are
# matched to the generating classes, and every estimate is recorded with its
# standard errors.
#
# Summaries. Every quantity is computed for each parameter separately (one
# loading, one intercept of one class, ...) and then summarized over the
# parameters of a type: pooling the estimates of different parameters would
# let biases of opposite sign cancel and would add the spread of the biases
# to the standard deviation. For each cell and parameter type the files
# give the mean and the largest absolute bias, the empirical standard
# deviation, the mean standard errors, the ratio of mean standard error to
# empirical standard deviation (mean and smallest over the parameters; and
# the same ratio to the scaled median absolute deviation, which measures the
# spread of the bulk of the estimates), and
# the coverage of the nominal 95% intervals (mean and smallest over the
# parameters). Coverage is given twice: over the replications whose solution
# converged, was replicated, and is admissible ("usable"), which is what an
# analyst following the workflow would report, and over all replications
# that have standard errors, which does not condition on the outcome.
#
# Usage, from the repository root:
#   Rscript simulation/10_recovery.R [repo = "."] [workers = 8] [reps = 500] [cells = all]
#                                    [tag = ""]
# `tag` is appended to the names of the output files, so that a run of some
# cells does not overwrite the results of the others.
# Set FMMFLOW_DEV=1 to run against the source tree.
#
# Rscript simulation/10_recovery.R <repo> summarize [tag] recomputes the
# summaries from a saved recovery_raw<tag>.rds without fitting anything.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
summarize_only <- length(args) >= 2L && identical(args[[2L]], "summarize")
workers <- if (length(args) >= 2L && !summarize_only) as.integer(args[[2L]]) else 8L
reps <- if (length(args) >= 3L && !summarize_only) as.integer(args[[3L]]) else 500L
only <- if (length(args) >= 4L && args[[4L]] != "all") strsplit(args[[4L]], ",")[[1L]] else NULL
tag <- if (summarize_only) (if (length(args) >= 3L) args[[3L]] else "") else
  if (length(args) >= 5L) args[[5L]] else ""
dev <- nzchar(Sys.getenv("FMMFLOW_DEV"))

tutorial_nu <- rbind(c(5.5, 5.2, 4.0, 3.0, 2.2, 2.0),
                     c(3.7, 3.9, 3.8, 4.0, 3.8, 3.9),
                     c(2.2, 2.0, 3.2, 4.2, 5.4, 5.6))
shrink <- function(nu, by) {
  centre <- colMeans(nu)
  sweep(sweep(nu, 2, centre) * by, 2, centre, "+")
}
moderate <- list(props = c(0.55, 0.30, 0.15), intercepts = shrink(tutorial_nu, 0.35))
cells <- list(
  easy = list(pop = list(n = 700), model = "fma", k = 3L),
  moderate = list(pop = c(list(n = 800), moderate), model = "fma", k = 3L),
  small = list(pop = c(list(n = 400), moderate), model = "fma", k = 3L),
  missing = list(pop = c(list(n = 800, missing = 0.10), moderate), model = "fma", k = 3L),
  nonnormal = list(pop = c(list(n = 800), moderate), model = "fma", k = 3L, skewed = TRUE),
  varying = list(pop = list(
    n = 900, props = c(0.45, 0.35, 0.20), intercepts = shrink(tutorial_nu, 0.45),
    loadings = rbind(c(0.85, 0.80, 0.75, 0.70, 0.80, 0.75),
                     c(0.45, 0.50, 0.40, 0.55, 0.45, 0.50),
                     c(0.70, 0.30, 0.75, 0.35, 0.70, 0.30)),
    resid_sd = rbind(rep(0.50, 6), rep(0.70, 6), c(0.45, 0.65, 0.45, 0.65, 0.45, 0.65))),
    model = "fmm4", k = 3L)
)
# the same populations, analyzed with residual variances held equal
for (nm in c("easy", "moderate", "small", "missing", "nonnormal")) {
  cells[[paste0(nm, "_eq")]] <- c(cells[[nm]], list(residuals = "equal"))
}
# Seeds belong to the population, not to the cell: the two analyses of a
# population see the same data sets, and a run of some cells uses the same
# seeds as a run of all.
populations <- c("easy", "moderate", "small", "missing", "nonnormal", "varying")
seed_base <- stats::setNames(1000000L * match(sub("_eq$", "", names(cells)), populations),
                             names(cells))
all_cells <- names(cells)
if (!is.null(only)) cells <- cells[names(cells) %in% only]
stopifnot(length(cells) > 0L)

one_rep <- function(task, cells) {
  cell <- cells[[task$cell]]
  ind <- paste0("y", 1:6)
  pop_args <- cell$pop
  if (isTRUE(cell$skewed)) pop_args$rdist <- function(n) (stats::rchisq(n, 4) - 4) / sqrt(8)
  d <- do.call(simulate_fmm, c(pop_args, list(seed = task$seed)))
  pop <- attr(d, "population")
  K <- length(pop$props)
  t0 <- proc.time()[[3L]]
  fit <- tryCatch(
    fit_fmm_single(d, ind, k = cell$k, model = cell$model,
                   residuals = if (is.null(cell$residuals)) "varying" else cell$residuals,
                   starts = fmm_starts(100L, 10L, seed = task$seed)),
    error = function(e) conditionMessage(e))
  secs <- proc.time()[[3L]] - t0
  head <- data.frame(cell = task$cell, rep = task$rep, seed = task$seed, secs = secs,
                     stringsAsFactors = FALSE)
  if (is.character(fit)) {
    return(list(fit = cbind(head, ok = FALSE, error = fit), est = NULL))
  }
  # match fitted classes to generating classes on the implied mean profiles
  true_mu <- lapply(seq_len(K), function(k) pop$intercepts[k, ] +
                      pop$loadings[k, ] * pop$factor_mean[k])
  perms <- function(v) if (length(v) == 1L) list(v) else
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  all_p <- perms(seq_len(K))
  cost <- vapply(all_p, function(p) sum(vapply(seq_len(K), function(k)
    sum((true_mu[[k]] - fit$mu[[p[k]]])^2), numeric(1))), numeric(1))
  p <- all_p[[which.min(cost)]]              # generating class k <-> reported class p[k]
  est <- fit$estimates
  truth <- rep(NA_real_, nrow(est))
  id <- rep(NA_character_, nrow(est))        # the parameter, named by its generating class
  for (i in seq_len(nrow(est))) {
    j <- match(est$indicator[i], ind)
    k_true <- if (is.na(est$class[i])) 1L else match(est$class[i], p)
    truth[i] <- switch(est$matrix[i],
      lambda = pop$loadings[k_true, j],
      nu = pop$intercepts[k_true, j],
      theta = pop$resid_sd[k_true, j]^2,
      NA_real_)
    id[i] <- paste0(est$matrix[i], "_", est$indicator[i],
                    if (is.na(est$class[i])) "" else paste0("_g", k_true))
  }
  keep <- !is.na(truth)
  modal <- match(classify(fit), p)           # reported class -> generating class
  theta <- est$estimate[est$matrix == "theta"]
  fit_row <- cbind(head, ok = TRUE, error = NA_character_,
                   loglik = fit$loglik, converged = fit$status$converged,
                   replicated = fit$status$replicated, admissible = fit$status$admissible,
                   reps = fit$best_ll_replications,
                   entropy = unname(fit$indices["entropy"]),
                   accuracy = mean(modal == d$class),
                   max_d_prop = max(abs(fit$weights[p] - pop$props)),
                   scaling = fit$scaling,
                   min_theta = min(theta),
                   ll_gain = fit$diagnostics$ll_gain,
                   scores_pd = fit$diagnostics$scores_pd,
                   smallest_class_n = min(fit$class_counts))
  list(fit = fit_row,
       est = data.frame(cell = task$cell, rep = task$rep, matrix = est$matrix[keep],
                        parameter = id[keep],
                        truth = truth[keep], estimate = est$estimate[keep],
                        se = est$se[keep], se_robust = est$se_robust[keep],
                        stringsAsFactors = FALSE))
}

`%||%` <- function(a, b) if (is.null(a)) b else a
out <- file.path(repo, "simulation", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw_file <- file.path(out, paste0("recovery_raw", tag, ".rds"))

if (summarize_only) {
  raw <- readRDS(raw_file)
  fits <- raw$fits; est <- raw$estimates; cells <- raw$cells; reps <- raw$reps
  version <- raw$version; mins <- raw$minutes; workers <- raw$workers %||% NA_integer_
} else {
  tasks <- do.call(rbind, lapply(seq_along(cells), function(i) {
    data.frame(cell = names(cells)[i], rep = seq_len(reps),
               seed = seed_base[[names(cells)[i]]] + seq_len(reps), stringsAsFactors = FALSE)
  }))
  task_list <- split(tasks, seq_len(nrow(tasks)))

  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(cl, c("dev", "repo"))
  invisible(parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(OpenMx))
    if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
    NULL
  }))
  t0 <- proc.time()[[3L]]
  res <- parallel::clusterApplyLB(cl, task_list, one_rep, cells = cells)
  mins <- (proc.time()[[3L]] - t0) / 60
  version <- parallel::clusterEvalQ(cl, as.character(utils::packageVersion("fmmflow")))[[1L]]
  parallel::stopCluster(cl)

  fits <- do.call(rbind, lapply(res, function(r) {
    f <- r$fit
    need <- c("loglik", "converged", "replicated", "admissible", "reps", "entropy",
              "accuracy", "max_d_prop", "scaling", "min_theta", "ll_gain", "scores_pd",
              "smallest_class_n")
    for (nm in setdiff(need, names(f))) f[[nm]] <- NA
    f
  }))
  est <- do.call(rbind, lapply(res, `[[`, "est"))
  saveRDS(list(fits = fits, estimates = est, cells = cells, reps = reps,
               version = version, minutes = mins, workers = workers), raw_file)
}

# --- summaries ------------------------------------------------------------------
fits$usable <- fits$ok & fits$converged %in% TRUE & fits$replicated %in% TRUE &
  fits$admissible %in% TRUE
est <- merge(est, fits[c("cell", "rep", "usable")])
z <- stats::qnorm(0.975)
est$err <- est$estimate - est$truth
est$cover_ml <- abs(est$err) <= z * est$se
est$cover_robust <- abs(est$err) <= z * est$se_robust

# one row per parameter of a cell
one_parameter <- function(d) {
  u <- d[d$usable, ]
  has_se <- is.finite(d$se) & is.finite(d$se_robust)
  sd_u <- if (nrow(u) > 1L) stats::sd(u$err) else NA_real_
  # spread of the bulk of the estimates: the median absolute deviation, scaled
  # to equal the standard deviation of a normal distribution
  mad_u <- if (nrow(u) > 1L) stats::mad(u$err) else NA_real_
  data.frame(
    cell = d$cell[1L], type = d$matrix[1L], parameter = d$parameter[1L], truth = d$truth[1L],
    n_usable = nrow(u), bias = mean(u$err), sd = sd_u, mad_sd = mad_u,
    mean_se_ml = mean(u$se, na.rm = TRUE), mean_se_robust = mean(u$se_robust, na.rm = TRUE),
    se_ml_over_sd = mean(u$se, na.rm = TRUE) / sd_u,
    se_robust_over_sd = mean(u$se_robust, na.rm = TRUE) / sd_u,
    se_ml_over_mad = mean(u$se, na.rm = TRUE) / mad_u,
    se_robust_over_mad = mean(u$se_robust, na.rm = TRUE) / mad_u,
    coverage_ml = mean(u$cover_ml, na.rm = TRUE),
    coverage_robust = mean(u$cover_robust, na.rm = TRUE),
    n_all = sum(has_se), bias_all = mean(d$err),
    coverage_ml_all = mean(d$cover_ml[has_se]),
    coverage_robust_all = mean(d$cover_robust[has_se]),
    stringsAsFactors = FALSE)
}
by_par <- do.call(rbind, lapply(split(est, list(est$cell, est$parameter), drop = TRUE),
                                one_parameter))
by_par <- by_par[order(match(by_par$cell, all_cells), by_par$type, by_par$parameter), ]
rownames(by_par) <- NULL

# one row per cell and parameter type: summaries over its parameters
lowest <- function(v) if (all(is.na(v))) NA_real_ else min(v, na.rm = TRUE)
summ <- do.call(rbind, lapply(split(by_par, list(by_par$cell, by_par$type), drop = TRUE),
                              function(d) {
  data.frame(
    cell = d$cell[1L], parameter = d$type[1L], n_parameters = nrow(d),
    n_usable = d$n_usable[1L],
    mean_abs_bias = mean(abs(d$bias)), max_abs_bias = max(abs(d$bias)),
    sd = mean(d$sd), mean_se_ml = mean(d$mean_se_ml), mean_se_robust = mean(d$mean_se_robust),
    se_ml_over_sd = mean(d$se_ml_over_sd), min_se_ml_over_sd = lowest(d$se_ml_over_sd),
    se_robust_over_sd = mean(d$se_robust_over_sd),
    min_se_robust_over_sd = lowest(d$se_robust_over_sd),
    se_ml_over_mad = mean(d$se_ml_over_mad), se_robust_over_mad = mean(d$se_robust_over_mad),
    coverage_ml = mean(d$coverage_ml), min_coverage_ml = lowest(d$coverage_ml),
    coverage_robust = mean(d$coverage_robust), min_coverage_robust = lowest(d$coverage_robust),
    n_all = d$n_all[1L], max_abs_bias_all = max(abs(d$bias_all)),
    coverage_ml_all = mean(d$coverage_ml_all), min_coverage_ml_all = lowest(d$coverage_ml_all),
    coverage_robust_all = mean(d$coverage_robust_all),
    min_coverage_robust_all = lowest(d$coverage_robust_all),
    stringsAsFactors = FALSE)
}))
rownames(summ) <- NULL
fit_summ <- do.call(rbind, lapply(split(fits, fits$cell), function(d) {
  u <- d[d$usable, ]
  data.frame(cell = d$cell[1L], replications = nrow(d), failed = sum(!d$ok),
             usable = nrow(u),
             not_converged = sum(d$converged %in% FALSE),
             not_replicated = sum(d$replicated %in% FALSE),
             not_admissible = sum(d$admissible %in% FALSE),
             mean_entropy = mean(d$entropy, na.rm = TRUE),
             mean_accuracy = mean(d$accuracy, na.rm = TRUE),
             mean_scaling = mean(d$scaling, na.rm = TRUE),
             mean_entropy_usable = mean(u$entropy, na.rm = TRUE),
             mean_accuracy_usable = mean(u$accuracy, na.rm = TRUE),
             mean_scaling_usable = mean(u$scaling, na.rm = TRUE),
             usable_min_theta_below_0.01 = sum(u$min_theta < 0.01, na.rm = TRUE),
             mean_seconds = mean(d$secs))
}))
summ <- summ[order(match(summ$cell, all_cells), summ$parameter), ]
fit_summ <- fit_summ[order(match(fit_summ$cell, all_cells)), ]
utils::write.csv(summ, file.path(out, paste0("recovery_parameters", tag, ".csv")),
                 row.names = FALSE)
utils::write.csv(by_par, file.path(out, paste0("recovery_by_parameter", tag, ".csv")),
                 row.names = FALSE)
utils::write.csv(fit_summ, file.path(out, paste0("recovery_fits", tag, ".csv")),
                 row.names = FALSE)

options(width = 250)
cat(sprintf("fmmflow %s | %d replications per cell | %s processes | %.1f min\n\n",
            version, reps, format(workers), mins))
print(fit_summ, row.names = FALSE, digits = 3)
cat("\nBy cell and parameter type (summaries over the parameters of the type):\n")
print(summ, row.names = FALSE, digits = 3)
