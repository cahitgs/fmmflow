#' Simulated factor mixture data under harder conditions
#'
#' A second simulated dataset, of the same kind as [fmm_sim] but under the
#' conditions in which decisions about a mixture model are difficult:
#' moderate class separation, unequal class sizes, and missing values. It
#' also carries a covariate and a distal outcome, so that analyses of the
#' estimated classes can be compared with the truth. The generating script
#' is in `data-raw/fmm_sim2.R`.
#'
#' The population has three classes and one common factor, with the
#' loadings, residual standard deviations, and factor distribution of
#' [fmm_sim] and class intercept profiles whose differences are shrunk to
#' 35% of those of [fmm_sim]; at the generating values the entropy is about
#' .68. Class membership depends on the covariate `x` through a multinomial
#' logit with class 1 as the reference: the logit of class 2 is
#' `-0.65 + 0.6 x` and that of class 3 is `-1.50 - 0.9 x`, which gives
#' marginal class proportions of about .52, .31, and .16. Ten percent of
#' the indicator values are missing completely at random. The distal
#' outcome `z` is normal with unit variance and class means 0, 0.6, and
#' 1.4. All generating values are stored with the data,
#' `attr(fmm_sim2, "population")`. A fitted model reports its classes by
#' the model-implied mean of the first indicator, which is the reverse of
#' the generating order: reported class 1 is generating class 3.
#'
#' The examples carry out the two analyses that correct for classification
#' error, with the quantities that [classification_error()] and
#' [bch_weights()] return: class means of the distal outcome by the BCH
#' method, and the regression of class membership on the covariate by the
#' three-step approach.
#'
#' @format A data frame with 800 rows and 10 columns:
#' \describe{
#'   \item{id}{Observation id.}
#'   \item{y1, y2, y3, y4, y5, y6}{Continuous indicators, with missing
#'     values.}
#'   \item{x}{Covariate that predicts class membership.}
#'   \item{z}{Distal outcome whose mean differs between classes.}
#'   \item{class}{True generating class (1, 2, or 3).}
#' }
#' @source Simulated; see `data-raw/fmm_sim2.R`.
#' @examples
#' \donttest{
#' ind <- paste0("y", 1:6)
#' fit <- fit_fmm_single(fmm_sim2, ind, k = 3, model = "fma", residuals = "equal",
#'                       starts = fmm_starts(50, 5, seed = 1))
#' D <- classification_error(fit)$D     # P(assigned class | latent class)
#' round(D, 2)
#'
#' # A distal outcome by the BCH method: class means of z
#' # (generating values, in the reported class order: 1.4, 0.6, 0)
#' z <- fmm_sim2$z
#' w <- bch_weights(fit)
#' colSums(w * z) / colSums(w)
#' tapply(z, classify(fit), mean)       # uncorrected, for comparison
#'
#' # A covariate by the three-step approach: multinomial logit of the class
#' # on x, with the classification probabilities held fixed. The probability
#' # of being assigned to class s is the sum over classes c of
#' # P(c | x) * D[c, s]. (Generating slopes, with reported class 3 as the
#' # reference: -0.9 for class 1 and 0.6 for class 2.)
#' three_step <- function(D, assigned, x) {
#'   X <- cbind(1, x)
#'   K <- nrow(D)
#'   negll <- function(g) {
#'     eta <- cbind(X %*% matrix(g, ncol = K - 1), 0)   # last class: reference
#'     P <- exp(eta) / rowSums(exp(eta))
#'     -sum(log(rowSums(P * t(D[, assigned]))))
#'   }
#'   opt <- stats::optim(rep(0, 2 * (K - 1)), negll, method = "BFGS", hessian = TRUE)
#'   cbind(estimate = opt$par, se = sqrt(diag(solve(opt$hessian))))
#' }
#' three_step(D, classify(fit), fmm_sim2$x)
#' three_step(diag(3), classify(fit), fmm_sim2$x)   # no correction
#' }
"fmm_sim2"
