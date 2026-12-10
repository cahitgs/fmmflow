#' Simulate data from a factor mixture model
#'
#' Generates data from a population factor mixture model in which, for an
#' observation `i` in latent class `c`,
#' `y_ij = intercepts[c, j] + loadings[c, j] * F_i + resid_sd[c, j] * e_ij`,
#' with `F_i = factor_mean[c] + factor_sd[c] * z_i`, and `z_i` and `e_ij`
#' independent draws with mean 0 and variance 1 (standard normal by
#' default). The latent class is drawn with probabilities `props`.
#'
#' The defaults reproduce the population used by the packaged [fmm_sim]
#' dataset: three latent profiles with *crossing* intercept shapes plus one
#' common factor. A latent profile analysis of such data needs additional
#' classes to reproduce the covariance that the factor produces within
#' classes; a factor mixture model has the factor for that. The population
#' is of the `fma`/`fmm3` type (class-specific intercepts, everything else
#' equal across classes).
#' The other presets have their own populations, reached through the
#' class-specific forms of the arguments: class-specific `loadings` and
#' `resid_sd` (`fmm4`, or `fma` with class-varying residual variances), or
#' equal intercepts with class-specific `factor_mean` and `factor_sd`
#' (`fmm1`, `fmm2`).
#'
#' @param n Number of observations.
#' @param props Numeric vector of class proportions (must sum to 1).
#' @param loadings Common-factor loadings: a numeric vector with one value
#'   per indicator (equal across classes), or a matrix with one row per
#'   class.
#' @param intercepts Numeric matrix of class-specific indicator intercepts,
#'   `length(props)` rows and one column per indicator. A vector is taken as
#'   intercepts that are equal across classes.
#' @param resid_sd Residual standard deviations: a numeric vector with one
#'   value per indicator (equal across classes), or a matrix with one row
#'   per class.
#' @param factor_sd Standard deviation of the common factor: one value, or
#'   one value per class.
#' @param factor_mean Mean of the common factor: one value, or one value per
#'   class.
#' @param missing Proportion of indicator values deleted completely at
#'   random: one value, or one value per indicator. A row is never left
#'   without any observed indicator.
#' @param rdist Function of one argument `n` returning `n` independent draws
#'   with mean 0 and variance 1, used for the factor and for the residuals.
#'   The default is the standard normal; for example
#'   `function(n) (stats::rchisq(n, 4) - 4) / sqrt(8)` gives skewed
#'   within-class distributions.
#' @param seed Optional integer passed to [set.seed()] for reproducibility.
#' @param return_class If `TRUE` (default) the returned data frame includes the
#'   true class membership in a `class` column.
#' @param class Optional integer vector of length `n` giving the class of
#'   every observation. When supplied, classes are not drawn from `props`;
#'   this is the way to let class membership depend on something else, for
#'   example a covariate.
#'
#' @return A data frame with columns `id`, `y1` ... `yJ`, and optionally
#'   `class` (the true generating class). The population parameters, in the
#'   class-by-indicator form in which they were used, are attached as the
#'   attribute `"population"`.
#'
#' @examples
#' d <- simulate_fmm(n = 300, seed = 1)
#' head(d)
#' table(d$class)
#'
#' # classes that differ only in how much of the factor they have
#' sev <- simulate_fmm(n = 300, props = c(0.6, 0.4),
#'                     intercepts = rep(3, 6),
#'                     factor_mean = c(0, 1.5), seed = 1)
#' attr(sev, "population")$factor_mean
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
                         factor_mean = 0,
                         missing = 0,
                         rdist = stats::rnorm,
                         seed = NULL,
                         return_class = TRUE,
                         class = NULL) {
  if (!is.numeric(n) || length(n) != 1L || n < 1) {
    stop("`n` must be a single positive number.", call. = FALSE)
  }
  n <- as.integer(n)
  K <- length(props)
  if (any(props <= 0) || abs(sum(props) - 1) > 1e-6) {
    stop("`props` must be positive and sum to 1.", call. = FALSE)
  }
  J <- if (is.matrix(loadings)) ncol(loadings) else length(loadings)

  # Bring a vector (equal across classes) or a matrix (one row per class)
  # to the K x J form used below.
  by_class <- function(x, name) {
    if (is.matrix(x)) {
      if (ncol(x) != J) {
        stop("`", name, "` must have one column per indicator (", J, ").",
             call. = FALSE)
      }
      if (nrow(x) != K) {
        stop("`", name, "` must have one row per class proportion (", K, ").",
             call. = FALSE)
      }
      return(unname(x))
    }
    if (length(x) != J) {
      stop("`", name, "` must have one value per indicator (", J, ").",
           call. = FALSE)
    }
    matrix(x, K, J, byrow = TRUE)
  }
  if (!is.matrix(intercepts) && length(intercepts) != J) {
    # keep the long-standing message for the common mistake
    stop("`intercepts` must have one column per loading (", J, ").", call. = FALSE)
  }
  if (is.matrix(intercepts) && ncol(intercepts) != J) {
    stop("`intercepts` must have one column per loading (", J, ").", call. = FALSE)
  }
  intercepts <- by_class(intercepts, "intercepts")
  if (!is.matrix(resid_sd) && length(resid_sd) != J) {
    stop("`resid_sd` must have the same length as `loadings`.", call. = FALSE)
  }
  loadings <- by_class(loadings, "loadings")
  resid_sd <- by_class(resid_sd, "resid_sd")
  per_class <- function(x, name) {
    if (!length(x) %in% c(1L, K)) {
      stop("`", name, "` must have one value, or one value per class (", K, ").",
           call. = FALSE)
    }
    rep_len(x, K)
  }
  factor_sd <- per_class(factor_sd, "factor_sd")
  factor_mean <- per_class(factor_mean, "factor_mean")
  if (any(resid_sd <= 0) || any(factor_sd <= 0)) {
    stop("`resid_sd` and `factor_sd` must be positive.", call. = FALSE)
  }
  if (!length(missing) %in% c(1L, J) || any(missing < 0) || any(missing >= 1)) {
    stop("`missing` must be one proportion, or one per indicator (", J,
         "), each in [0, 1).", call. = FALSE)
  }
  missing <- rep_len(missing, J)
  if (!is.null(class) && (length(class) != n || anyNA(class) ||
                          !all(class %in% seq_len(K)))) {
    stop("`class` must give a class from 1 to ", K, " for each of the ", n,
         " observations.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  cls <- if (is.null(class)) {
    sample.int(K, size = n, replace = TRUE, prob = props)
  } else {
    as.integer(class)
  }
  f <- factor_mean[cls] + factor_sd[cls] * rdist(n)
  eps <- matrix(rdist(n * J), n, J)
  y <- intercepts[cls, , drop = FALSE] +
    loadings[cls, , drop = FALSE] * f +
    resid_sd[cls, , drop = FALSE] * eps
  if (any(missing > 0)) {
    gone <- matrix(stats::runif(n * J), n, J) < rep(missing, each = n)
    # a row with nothing observed carries no information: give one value back
    empty <- which(rowSums(!gone) == 0L)
    for (i in empty) gone[i, sample.int(J, 1L)] <- FALSE
    y[gone] <- NA_real_
  }
  colnames(y) <- paste0("y", seq_len(J))
  out <- data.frame(id = seq_len(n), y)
  if (return_class) out$class <- cls
  attr(out, "population") <- list(
    props = props, intercepts = intercepts, loadings = loadings,
    resid_sd = resid_sd, factor_mean = factor_mean, factor_sd = factor_sd,
    missing = missing)
  out
}
