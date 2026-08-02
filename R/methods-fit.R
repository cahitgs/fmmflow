# S3 methods for a single fitted model.

#' @export
print.fmmflow_fit <- function(x, digits = 3, ...) {
  cat(sprintf("fmmflow fit: %s, k = %d (n = %d)\n", x$model, x$k, x$n))
  cat(sprintf("  LL = %.3f | npar = %d | AIC = %.2f | BIC = %.2f | aBIC = %.2f\n",
              x$loglik, x$npar, x$indices["AIC"], x$indices["BIC"],
              x$indices["aBIC"]))
  if (x$k > 1L) {
    cat(sprintf("  entropy = %.3f | smallest class = %.1f%% | min avg PP = %.3f\n",
                x$indices["entropy"], x$indices["smallest_class_pct"],
                x$indices["min_avg_pp"]))
    cat("  class proportions: ",
        paste(sprintf("%.3f", x$weights), collapse = ", "), "\n", sep = "")
  }
  cat("  status: ", x$status$reason,
      if (!x$status$ok) " [NOT CONVERGED]" else "", "\n", sep = "")
  cat(sprintf("  best -2LL replicated by %d final-stage start(s)\n",
              x$best_ll_replications))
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
  cat("\nParameter estimates (reported class order):\n")
  est <- f$estimates
  est$estimate <- round(est$estimate, x$digits)
  est$se <- round(est$se, x$digits)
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
