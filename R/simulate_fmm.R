#' Simulate data from a factor mixture model
#'
#' Generates data from a population factor mixture model in which
#' `y_ij = intercepts[c_i, j] + loadings[j] * F_i + resid_sd[j] * e_ij`,
#' with `F_i ~ N(0, factor_sd^2)`, `e_ij ~ N(0, 1)`, and latent class
#' `c_i` drawn with probabilities `props`. The defaults reproduce the
#' population used by the packaged [fmm_sim] dataset: three latent
#' profiles with *crossing* intercept shapes plus one common factor, the
#' textbook scenario in which a plain latent profile analysis confounds
#' the shared level with profile shape while a factor mixture model
#' separates them.
#'
#' @param n Number of observations.
#' @param props Numeric vector of class proportions (must sum to 1).
#' @param loadings Numeric vector of common-factor loadings, one per indicator.
#' @param intercepts Numeric matrix of class-specific indicator intercepts,
#'   `length(props)` rows and `length(loadings)` columns.
#' @param resid_sd Numeric vector of residual standard deviations, one per
#'   indicator.
#' @param factor_sd Standard deviation of the common factor.
#' @param seed Optional integer passed to [set.seed()] for reproducibility.
#' @param return_class If `TRUE` (default) the returned data frame includes the
#'   true class membership in a `class` column.
#'
#' @return A data frame with columns `id`, `y1` ... `yJ`, and optionally
#'   `class` (the true generating class).
#'
#' @examples
#' d <- simulate_fmm(n = 300, seed = 1)
#' head(d)
#' table(d$class)
#' @export
simulate_fmm <- function(n = 700,
                         props = c(0.35, 0.33, 0.32),
                         loadings = c(0.80, 0.85, 0.70, 0.75, 0.80, 0.70),
                         intercepts = rbind(
                           c(5.5, 5.2, 4.0, 3.0, 2.2, 2.0),
                           c(3.7, 3.9, 3.8, 4.0, 3.8, 3.9),
                           c(2.2, 2.0, 3.2, 4.2, 5.4, 5.6)),
                         resid_sd = c(0.50, 0.55, 0.50, 0.55, 0.50, 0.55),
                         factor_sd = 1,
                         seed = NULL,
                         return_class = TRUE) {
  if (!is.numeric(n) || length(n) != 1L || n < 1) {
    stop("`n` must be a single positive number.", call. = FALSE)
  }
  n <- as.integer(n)
  intercepts <- as.matrix(intercepts)
  J <- length(loadings)
  K <- length(props)
  if (any(props <= 0) || abs(sum(props) - 1) > 1e-6) {
    stop("`props` must be positive and sum to 1.", call. = FALSE)
  }
  if (ncol(intercepts) != J) {
    stop("`intercepts` must have one column per loading (", J, ").", call. = FALSE)
  }
  if (nrow(intercepts) != K) {
    stop("`intercepts` must have one row per class proportion (", K, ").", call. = FALSE)
  }
  if (length(resid_sd) != J) {
    stop("`resid_sd` must have the same length as `loadings`.", call. = FALSE)
  }
  if (any(resid_sd <= 0) || factor_sd <= 0) {
    stop("`resid_sd` and `factor_sd` must be positive.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  cls <- sample.int(K, size = n, replace = TRUE, prob = props)
  f <- stats::rnorm(n, 0, factor_sd)
  eps <- matrix(stats::rnorm(n * J), n, J)
  y <- intercepts[cls, , drop = FALSE] +
    tcrossprod(f, loadings) +
    sweep(eps, 2, resid_sd, `*`)
  colnames(y) <- paste0("y", seq_len(J))
  out <- data.frame(id = seq_len(n), y)
  if (return_class) out$class <- cls
  out
}
