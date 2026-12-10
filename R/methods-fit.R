# S3 methods for a single fitted model.

#' @export
print.fmmflow_fit <- function(x, digits = 3, ...) {
  cat(sprintf("fmmflow fit: %s, k = %d (n = %d)\n", x$model, x$k, x$n))
  cat(sprintf("  LL = %.3f | npar = %d | AIC = %.2f | BIC = %.2f | aBIC = %.2f\n",
              x$loglik, x$npar, x$indices["AIC"], x$indices["BIC"],
              x$indices["aBIC"]))
  counts <- x$class_counts %||% tabulate(x$assignment, x$k)
  if (x$k > 1L) {
    cat(sprintf("  entropy = %.3f | smallest class = %.1f%% (n = %d) | min avg PP = %.3f\n",
                x$indices["entropy"], x$indices["smallest_class_pct"],
                min(counts), x$indices["min_avg_pp"]))
    cat("  class proportions: ",
        paste(sprintf("%.3f", x$weights), collapse = ", "), "\n", sep = "")
    cat("  class counts:      ", paste(counts, collapse = ", "),
        " (modal assignment)\n", sep = "")
  }
  # Three separate questions: did the optimizer converge, was the best
  # loglikelihood reached repeatedly, and is the solution a proper one.
  yn <- function(z) if (isTRUE(z)) "yes" else "NO"
  cat(sprintf("  converged:  %s (optimizer status: %s)\n",
              yn(x$status$converged %||% x$status$ok), x$status$reason))
  cat(sprintf("  replicated: %s (best loglikelihood reached by %d of %d random final-stage starts)\n",
              yn(x$status$replicated), x$best_ll_replications,
              sum(x$starts_log$stage == 2L &
                    !(x$starts_log$anchor %in% c("nested", "supplied")))))
  cat(sprintf("  admissible: %s\n", yn(x$status$admissible)))
  if (!is.na(x$status$note %||% NA_character_)) {
    cat("  note: ", x$status$note, "\n", sep = "")
  }
  invisible(x)
}

#' @export
summary.fmmflow_fit <- function(object, digits = 3, ...) {
  structure(list(fit = object, digits = digits), class = "summary.fmmflow_fit")
}

#' @export
print.summary.fmmflow_fit <- function(x, ...) {
  f <- x$fit
  print(f)
  d <- f$diagnostics
  if (!is.null(d)) {
    cat("\nDiagnostics of the final optimizer pass:\n")
    cat(sprintf("  largest absolute gradient (loglikelihood scale): %s\n",
                if (is.na(d$gradient_max)) "unavailable"
                else formatC(d$gradient_max, format = "e", digits = 1)))
    gain <- d$ll_gain %||% NA_real_
    cat(sprintf("  loglikelihood gain of a Newton step: %s\n",
                if (is.na(gain)) "unavailable"
                else formatC(gain, format = "e", digits = 1)))
    cat(sprintf("  information matrix positive definite: %s%s\n",
                if (is.na(d$hessian_pd)) "unavailable"
                else if (d$hessian_pd) "yes" else "NO",
                if (is.na(d$condition_number)) ""
                else sprintf(" (condition number %s)",
                             formatC(d$condition_number, format = "g", digits = 3))))
    cat("  parameters at a bound: ",
        if (length(d$at_bound)) paste(d$at_bound, collapse = ", ") else "none",
        "\n", sep = "")
  }
  cat("\nParameter estimates (reported class order):\n")
  est <- f$estimates
  est$estimate <- round(est$estimate, x$digits)
  est$se <- round(est$se, x$digits)
  if (!is.null(est$se_robust)) est$se_robust <- round(est$se_robust, x$digits)
  print(est, row.names = FALSE)
  if (f$k > 1L) {
    cat("\nAverage posterior probability by assigned class:\n")
    app <- round(f$avg_posterior, x$digits)
    names(app) <- paste0("class", seq_along(app))
    print(app)
  }
  invisible(x)
}

#' @export
coef.fmmflow_fit <- function(object, type = c("vector", "tidy"), ...) {
  type <- match.arg(type)
  if (type == "vector") {
    stats::setNames(object$estimates$estimate, object$estimates$label)
  } else {
    object$estimates
  }
}

#' Covariance matrix of the parameter estimates
#'
#' @param object A `fmmflow_fit`.
#' @param type `"ml"` (default) for the maximum-likelihood covariance
#'   matrix, the inverse of the observed information; `"robust"` for the
#'   sandwich covariance matrix that underlies the `se_robust` column of
#'   the estimates (the Mplus MLR estimator).
#' @param ... Unused.
#' @return A square matrix with one row and column per free parameter, named
#'   by the parameter labels and in the order of `coef()`, so that
#'   `coef(fit) / sqrt(diag(vcov(fit)))` gives the z statistics.
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' sqrt(diag(vcov(fit, type = "robust")))[1:3]
#' }
#' @export
vcov.fmmflow_fit <- function(object, type = c("ml", "robust"), ...) {
  type <- match.arg(type)
  if (is.null(object$vcov)) {
    stop("This fit carries no covariance matrix; refit it with the current ",
         "version of fmmflow.", call. = FALSE)
  }
  object$vcov[[type]]
}

#' @export
logLik.fmmflow_fit <- function(object, ...) {
  structure(object$loglik, df = object$npar, nobs = object$n,
            class = "logLik")
}

#' @export
plot.fmmflow_fit <- function(x, type = c("profiles"), standardized = FALSE,
                             ...) {
  type <- match.arg(type)
  plot_profiles(x, standardized = standardized, ...)
}
