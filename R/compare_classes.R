#' Correspondence between the classes of two fitted models
#'
#' Classes are reported in a deterministic order (by default, ascending
#' model-implied mean of the first indicator), which makes the labels of
#' one fitted model reproducible. It does not make "class 1" the same
#' profile in two different models: across class counts, data sets, or
#' presets a profile can split, merge with another, or change rank on the
#' ordering indicator. Which class of one solution corresponds to which
#' class of another has to be read from the whole pattern, and this
#' function lays that pattern out.
#'
#' @param a,b Two `fmmflow_fit` objects with the same indicators.
#'
#' @return A list of class `fmm_class_comparison` with
#'   * `distance`: for every class of `a` (rows) and class of `b`
#'     (columns), the root mean squared difference between their
#'     model-implied indicator means, in units of the pooled within-class
#'     standard deviations of `a`. Small values mean similar profiles;
#'   * `nearest`: for each class of `a`, the class of `b` with the closest
#'     profile, and for each class of `b`, the closest class of `a`;
#'   * `crosstab`: when both models were fitted to the same rows, the
#'     cross-tabulation of the two modal assignments (otherwise `NULL`).
#'     A class of `a` that is spread over two columns has split.
#'
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 2:3, model = "fma",
#'                starts = fmm_starts(20, 5, seed = 1), verbose = FALSE)
#' compare_classes(run$fits$k2, run$fits$k3)
#' }
#' @export
compare_classes <- function(a, b) {
  stopifnot(inherits(a, "fmmflow_fit"), inherits(b, "fmmflow_fit"))
  if (!identical(a$indicators, b$indicators)) {
    stop("The two models must have the same indicators, in the same order.",
         call. = FALSE)
  }
  # pooled within-class standard deviation of each indicator in `a`
  within <- Reduce(`+`, Map(function(s, w) w * diag(s), a$sigma, a$weights))
  scale <- sqrt(within)
  distance <- vapply(b$mu, function(mb) {
    vapply(a$mu, function(ma) sqrt(mean(((ma - mb) / scale)^2)), numeric(1))
  }, numeric(a$k))
  distance <- matrix(distance, a$k, b$k,
                     dimnames = list(a = paste0("class", seq_len(a$k)),
                                     b = paste0("class", seq_len(b$k))))
  crosstab <- NULL
  if (nrow(a$posterior) == nrow(b$posterior)) {
    crosstab <- table(a = factor(classify(a), levels = seq_len(a$k)),
                      b = factor(classify(b), levels = seq_len(b$k)))
  }
  structure(list(
    distance = distance,
    nearest = list(a_to_b = apply(distance, 1, which.min),
                   b_to_a = apply(distance, 2, which.min)),
    crosstab = crosstab
  ), class = "fmm_class_comparison")
}

#' @export
print.fmm_class_comparison <- function(x, digits = 2, ...) {
  cat("Profile distance between classes (rows: first model, columns: second;\n",
      "root mean squared difference of implied means, in within-class SD units):\n",
      sep = "")
  print(round(x$distance, digits))
  cat("\nClosest class of the second model, for each class of the first: ",
      paste(x$nearest$a_to_b, collapse = ", "), "\n", sep = "")
  cat("Closest class of the first model, for each class of the second: ",
      paste(x$nearest$b_to_a, collapse = ", "), "\n", sep = "")
  if (!is.null(x$crosstab)) {
    cat("\nModal assignments (rows: first model, columns: second):\n")
    print(x$crosstab)
  }
  invisible(x)
}
