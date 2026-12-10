#' How much of the class differences is level, and how much is shape
#'
#' Classes whose intercepts differ can differ in overall level, in profile
#' shape, or in both; a factor mixture model does not decide this by
#' itself. `shape_level()` splits the model-implied class mean profiles
#' into the part that lies along one direction (the level) and the
#' remainder (the shape), and reports how much of the between-class
#' variation each part carries. It is a description of a fitted solution,
#' not a test.
#'
#' The class means are first put in z units, each indicator divided by its
#' model-implied total standard deviation, and centered at the mixture
#' mean. The level direction is then
#'
#' * `"factor"`: the loadings, in the same z units. A difference between
#'   classes along this direction is exactly what a difference in their
#'   factor means would produce, so this is the part of the class
#'   differences that the common factor could have carried. Needs a preset
#'   with class-invariant loadings (`fmm1`, `fmm2`, `fmm3`, `fma`).
#' * `"elevation"`: all indicators up or down by the same amount, the
#'   elevation of classical profile analysis (Cronbach & Gleser, 1953).
#'   Available for every preset, including `lpa`.
#'
#' Each class profile is projected on the direction. With class proportions
#' as weights, the between-class sum of squares of the profiles is the sum
#' of a level part and a shape part; `share_level` is the level part
#' divided by the total. A value near 1 says the classes are essentially
#' ordered along one dimension, however many there are; a value near 0
#' says they differ in pattern at the same overall level.
#'
#' @param fit A `fmmflow_fit` with at least two classes.
#' @param direction `"factor"` or `"elevation"`; the default is `"factor"`
#'   where it is available and `"elevation"` otherwise.
#'
#' @return A list of class `fmm_shape_level` with `share_level`,
#'   `share_shape`, `direction` (the unit vector used), `level` (one score
#'   per class, in z units along the direction, centered at the mixture
#'   mean), `shape` (class-by-indicator matrix of what remains of each
#'   profile), and `profiles` (the centered z-unit class means that were
#'   decomposed).
#'
#' @references
#' Cronbach, L. J., & Gleser, G. C. (1953). Assessing similarity between
#' profiles. *Psychological Bulletin, 50*(6), 456-473.
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 3, model = "fma",
#'                       starts = fmm_starts(20, 5, seed = 1))
#' shape_level(fit)
#' }
#' @export
shape_level <- function(fit, direction = NULL) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  if (fit$k < 2L) stop("`fit` must have at least two classes.", call. = FALSE)
  est <- fit$estimates
  invariant_loadings <- any(est$matrix == "lambda") &&
    all(is.na(est$class[est$matrix == "lambda"]))
  if (is.null(direction)) {
    direction <- if (invariant_loadings) "factor" else "elevation"
  }
  direction <- match.arg(direction, c("factor", "elevation"))
  if (direction == "factor" && !invariant_loadings) {
    stop("direction = \"factor\" needs a preset with class-invariant loadings ",
         "(fmm1, fmm2, fmm3, fma); use direction = \"elevation\".", call. = FALSE)
  }
  ind <- fit$indicators
  J <- length(ind)
  w <- fit$weights
  mu <- do.call(rbind, fit$mu)
  grand <- colSums(mu * w)
  # model-implied total variance: within-class plus between-class
  within <- Reduce(`+`, Map(function(s, p) p * diag(s), fit$sigma, w))
  between <- colSums(sweep(mu, 2, grand)^2 * w)
  sd_total <- sqrt(within + between)
  Z <- sweep(sweep(mu, 2, grand), 2, sd_total, "/")
  d <- if (direction == "factor") {
    lam <- est$estimate[est$matrix == "lambda"][match(ind, est$indicator[est$matrix == "lambda"])]
    lam / sd_total
  } else {
    rep(1, J)
  }
  d <- d / sqrt(sum(d^2))
  level <- drop(Z %*% d)
  shape <- Z - tcrossprod(level, d)
  ss_total <- sum(w * rowSums(Z^2))
  ss_level <- sum(w * level^2)
  dimnames(Z) <- dimnames(shape) <- list(paste0("class", seq_len(fit$k)), ind)
  structure(list(
    share_level = ss_level / ss_total,
    share_shape = 1 - ss_level / ss_total,
    direction_type = direction,
    direction = stats::setNames(d, ind),
    level = stats::setNames(level, paste0("class", seq_len(fit$k))),
    shape = shape,
    profiles = Z
  ), class = "fmm_shape_level")
}

#' @export
print.fmm_shape_level <- function(x, digits = 2, ...) {
  cat(sprintf("Between-class differences in the implied mean profiles (z units), split along the %s direction:\n",
              x$direction_type))
  cat(sprintf("  level: %.1f%%   shape: %.1f%%\n", 100 * x$share_level,
              100 * x$share_shape))
  cat("\nLevel score of each class (z units along the direction):\n")
  print(round(x$level, digits))
  cat("\nShape: what remains of each class profile after removing its level:\n")
  print(round(x$shape, digits))
  invisible(x)
}
