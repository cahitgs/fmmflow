#' Information criteria from a loglikelihood
#'
#' Exposed for transparency and unit testing. Formulas (with `p` free
#' parameters and `N` analyzed rows): `AIC = -2LL + 2p`;
#' `BIC = -2LL + p log(N)`; sample-size-adjusted
#' `aBIC = -2LL + p log((N + 2) / 24)`; `CAIC = -2LL + p (log(N) + 1)`;
#' `AWE = -2LL + 2p (log(N) + 1.5)`.
#'
#' @param loglik Maximized loglikelihood.
#' @param npar Number of free parameters.
#' @param n Number of analyzed rows.
#' @return Named numeric vector with `LL`, `npar`, `AIC`, `BIC`, `aBIC`,
#'   `CAIC`, and `AWE`.
#' @examples
#' ic_from_ll(-4933.760, 44, 700)
#' @export
ic_from_ll <- function(loglik, npar, n) {
  m2ll <- -2 * loglik
  c(LL = loglik,
    npar = npar,
    AIC = m2ll + 2 * npar,
    BIC = m2ll + npar * log(n),
    aBIC = m2ll + npar * log((n + 2) / 24),
    CAIC = m2ll + npar * (log(n) + 1),
    AWE = m2ll + 2 * npar * (log(n) + 1.5))
}

# Raw and normalized (Mplus-style relative) entropy of a posterior matrix.
entropy_stats <- function(post) {
  K <- ncol(post)
  N <- nrow(post)
  p <- pmin(pmax(post, 1e-12), 1)
  raw <- -sum(p * log(p))
  list(entropy_raw = raw,
       entropy = if (K == 1L) NA_real_ else 1 - raw / (N * log(K)))
}

# Average posterior probability of membership among rows assigned to each
# class (the diagonal of the Mplus classification-quality table).
avg_posteriors <- function(post, assignment) {
  vapply(seq_len(ncol(post)), function(kk) {
    rows <- assignment == kk
    if (!any(rows)) return(NA_real_)
    mean(post[rows, kk])
  }, numeric(1))
}

fit_row <- function(f) {
  ix <- f$indices
  data.frame(
    model = f$model,
    k = f$k,
    npar = f$npar,
    LL = unname(ix["LL"]),
    converged = isTRUE(f$status$converged %||% f$status$ok),
    replicated = isTRUE(f$status$replicated),
    admissible = isTRUE(f$status$admissible),
    best_ll_reps = f$best_ll_replications,
    AIC = unname(ix["AIC"]),
    BIC = unname(ix["BIC"]),
    aBIC = unname(ix["aBIC"]),
    CAIC = unname(ix["CAIC"]),
    AWE = unname(ix["AWE"]),
    entropy = unname(ix["entropy"]),
    smallest_class_pct = unname(ix["smallest_class_pct"]),
    smallest_class_n = as.integer(unname(ix["smallest_class_n"])),
    min_avg_pp = unname(ix["min_avg_pp"]),
    warnings = if (is.na(f$status$note %||% NA_character_)) "" else f$status$note,
    stringsAsFactors = FALSE
  )
}

#' Publication-ready model comparison table
#'
#' @param x A `fmmflow_run`, a single `fmmflow_fit`, or a list of runs/fits
#'   (e.g. an LPA run and an FMA run to compare model families).
#' @param digits Optional rounding applied to numeric columns.
#' @param file Optional path; when given the table is written as CSV and
#'   returned invisibly.
#' @param ... Unused.
#' @return A data frame with one row per fitted model: `model`, `k`, `npar`,
#'   `LL`, `converged`, `replicated`, `admissible`, `best_ll_reps`, `AIC`,
#'   `BIC`, `aBIC`, `CAIC`, `AWE`, `entropy`, `smallest_class_pct`,
#'   `smallest_class_n`, `min_avg_pp`, `warnings`.
#'
#'   Three columns answer three different questions about a solution.
#'   `converged`: the optimizer's final pass ended with a status of 0 or 1
#'   and the analytic gradient confirms that the reported point is a
#'   stationary point (see [fit_fmm_single()]). `replicated`: at least
#'   `min_reps` random final-stage starts (see [fmm_starts()]) reached the
#'   best loglikelihood, whose count is `best_ll_reps`. `admissible`: no
#'   variance parameter is at its lower bound, every class has members, and
#'   the information matrix is positive definite. A model that could not be
#'   estimated at all has no row; [fit_fmm()] lists it in `failed`.
#'   `smallest_class_pct` and `smallest_class_n` are the share and the number
#'   of observations assigned to the smallest class by modal assignment.
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:2, model = "lpa",
#'                starts = fmm_starts(4, 2, seed = 1), verbose = FALSE)
#' fit_table(run)
#' }
#' @export
fit_table <- function(x, digits = NULL, file = NULL, ...) {
  UseMethod("fit_table")
}

#' @export
fit_table.fmmflow_fit <- function(x, digits = NULL, file = NULL, ...) {
  finish_table(fit_row(x), digits, file)
}

#' @export
fit_table.fmmflow_run <- function(x, digits = NULL, file = NULL, ...) {
  tab <- do.call(rbind, lapply(x$fits, fit_row))
  rownames(tab) <- NULL
  finish_table(tab, digits, file)
}

#' @export
fit_table.list <- function(x, digits = NULL, file = NULL, ...) {
  tab <- do.call(rbind, lapply(x, function(el) fit_table(el)))
  rownames(tab) <- NULL
  finish_table(tab, digits, file)
}

finish_table <- function(tab, digits, file) {
  if (!is.null(digits)) {
    num <- vapply(tab, is.numeric, logical(1)) & !names(tab) %in% c("k", "npar")
    tab[num] <- lapply(tab[num], round, digits = digits)
  }
  if (!is.null(file)) {
    utils::write.csv(tab, file, row.names = FALSE)
    return(invisible(tab))
  }
  tab
}
