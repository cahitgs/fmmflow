#' Fit a factor mixture model across a range of class counts
#'
#' The main entry point of fmmflow: validates the data
#' ([check_fmm_data()]), fits the chosen preset for each number of classes
#' in `classes` with Mplus-style multiple random starts
#' ([fit_fmm_single()]), and collects fit indices for class enumeration.
#'
#' @inheritParams fit_fmm_single
#' @param classes Integer vector of class counts to fit (e.g. `1:5`).
#' @param sort_classes Reporting order of classes; see `sort_by` in
#'   [fit_fmm_single()].
#' @param verbose Print progress messages.
#' @param progress Optional callback `function(step, total, label)`, called
#'   before each model is fitted (a hook for interactive front ends).
#' @param nested If `TRUE` (default), the search for the k-class model also
#'   starts next to the (k - 1)-class solution whenever that model is part
#'   of the same run (see `nest_from` in [fit_fmm_single()]). Set to
#'   `FALSE` to fit every class count independently of the others.
#' @param hessian If `FALSE`, no standard errors are computed (see
#'   [fit_fmm_single()]); for runs in which only the loglikelihoods are
#'   needed, such as simulations.
#'
#' @return An object of class `fmmflow_run` with elements `fits` (named list
#'   `"k1"`, `"k2"`, ... of `fmmflow_fit` objects), `table` (the
#'   [fit_table()] data frame), `failed` (class counts that raised errors,
#'   if any), plus metadata (`model`, `residuals`, `indicators`, `n`,
#'   `starts`, `timing`, `call`).
#'
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:3, model = "fma",
#'                starts = fmm_starts(8, 2, seed = 1))
#' run
#' plot(run, type = "ic")
#' }
#' @export
fit_fmm <- function(data, indicators, classes = 1:5,
                    model = c("fma", "fmm1", "fmm2", "fmm3", "fmm4", "lpa"),
                    residuals = c("varying", "equal"),
                    starts = fmm_starts(),
                    sort_classes = c("intercept", "size", "none"),
                    na_action = c("fiml", "listwise"),
                    optimizer = c("CSOLNP", "SLSQP", "NPSOL"),
                    verbose = TRUE, progress = NULL, nested = TRUE,
                    hessian = TRUE) {
  model <- match.arg(model)
  residuals <- match.arg(residuals)
  sort_classes <- match.arg(sort_classes)
  na_action <- match.arg(na_action)
  optimizer <- match.arg(optimizer)
  classes <- sort(unique(as.integer(classes)))
  stopifnot(length(classes) >= 1L, all(classes >= 1L))

  chk <- check_fmm_data(data, indicators)
  if (verbose && length(chk$notes)) {
    message("Data notes: ", paste(chk$notes, collapse = " "))
  }

  fits <- list()
  timing <- numeric(0)
  failed <- integer(0)
  for (i in seq_along(classes)) {
    k <- classes[i]
    if (is.function(progress)) progress(i, length(classes), paste0("k = ", k))
    if (verbose) {
      message(sprintf("Fitting %s with k = %d (%d/%d) ...", model, k, i,
                      length(classes)))
    }
    t0 <- proc.time()[[3L]]
    res <- tryCatch(
      fit_fmm_single(data, indicators, k = k, model = model,
                     residuals = residuals, starts = starts,
                     sort_by = sort_classes, na_action = na_action,
                     optimizer = optimizer, verbose = FALSE,
                     nest_from = if (nested) fits[[paste0("k", k - 1L)]],
                     hessian = hessian),
      error = function(e) {
        warning("k = ", k, " failed: ", conditionMessage(e), call. = FALSE)
        NULL
      }
    )
    timing[paste0("k", k)] <- round(proc.time()[[3L]] - t0, 2)
    if (is.null(res)) {
      failed <- c(failed, k)
    } else {
      fits[[paste0("k", k)]] <- res
    }
  }
  if (!length(fits)) {
    stop("No model in classes = ", paste(classes, collapse = ", "),
         " could be fitted.", call. = FALSE)
  }

  run <- structure(list(
    fits = fits,
    table = NULL,
    failed = failed,
    model = model,
    residuals = residuals,
    indicators = indicators,
    n = fits[[1L]]$n,
    starts = starts,
    timing = timing,
    call = match.call()
  ), class = "fmmflow_run")
  run$table <- fit_table(run)
  run
}
