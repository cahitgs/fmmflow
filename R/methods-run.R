# S3 methods for an enumeration run.

#' @export
print.fmmflow_run <- function(x, digits = 2, ...) {
  cat(sprintf("fmmflow enumeration: %s, k = %s (n = %d)\n", x$model,
              paste(vapply(x$fits, `[[`, integer(1), "k"), collapse = ", "),
              x$n))
  if (length(x$failed)) {
    cat("  failed: k = ", paste(x$failed, collapse = ", "), "\n", sep = "")
  }
  tab <- x$table
  drop_cols <- c("model", "warnings")
  print(finish_table(tab[setdiff(names(tab), drop_cols)], digits, NULL),
        row.names = FALSE)
  warn <- tab$warnings[nzchar(tab$warnings)]
  if (length(warn)) {
    cat("  warnings:\n")
    for (i in which(nzchar(tab$warnings))) {
      cat(sprintf("   - k = %d: %s\n", tab$k[i], tab$warnings[i]))
    }
  }
  invisible(x)
}

#' @export
summary.fmmflow_run <- function(object, ...) {
  tab <- object$table
  conv <- tab[tab$converged, , drop = FALSE]
  pick <- function(col) {
    if (!nrow(conv)) return(NA_integer_)
    conv$k[which.min(conv[[col]])]
  }
  structure(list(
    run = object,
    best = c(AIC = pick("AIC"), BIC = pick("BIC"), aBIC = pick("aBIC"),
             CAIC = pick("CAIC"), AWE = pick("AWE"))
  ), class = "summary.fmmflow_run")
}

#' @export
print.summary.fmmflow_run <- function(x, ...) {
  print(x$run)
  cat("\nPreferred k by criterion:\n")
  print(x$best)
  cat("\nGuidance: prefer BIC/aBIC minima (or their elbow), check that the\n")
  cat("best loglikelihood replicated, entropy, and smallest-class size, and\n")
  cat("weigh substantive interpretability before settling on k.\n")
  invisible(x)
}

#' @export
plot.fmmflow_run <- function(x, type = c("ic", "profiles", "entropy"),
                             k = NULL, ...) {
  type <- match.arg(type)
  if (type == "ic") return(plot_ic(x, ...))
  if (type == "entropy") return(plot_entropy(x))
  ks <- vapply(x$fits, `[[`, integer(1), "k")
  if (is.null(k)) {
    conv <- x$table[x$table$converged, , drop = FALSE]
    k <- if (nrow(conv)) conv$k[which.min(conv$BIC)] else ks[length(ks)]
    message("Plotting profiles for k = ", k, " (best BIC).")
  }
  if (!k %in% ks) stop("k = ", k, " is not part of this run.", call. = FALSE)
  plot_profiles(x$fits[[paste0("k", k)]], ...)
}
