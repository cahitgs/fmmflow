# Posterior class probabilities.
#
# Computed directly from the fitted class-conditional moments (means and
# covariances evaluated from each class submodel's expMean/expCov algebras)
# and the mixing proportions, rather than from OpenMx internals. Rows are
# grouped by missing-data pattern and each class log-density is evaluated on
# the observed subset of variables, matching FIML. The chain is validated by
# reconstructing the model's total -2 loglikelihood from these row
# likelihoods (see fit_fmm_single), which fails loudly if any piece drifts.

# Multivariate normal log-density via Cholesky; x is a matrix of rows.
ldmvnorm <- function(x, mu, Sigma) {
  x <- as.matrix(x)
  p <- ncol(x)
  R <- chol(Sigma)
  dev <- sweep(x, 2, mu, `-`)
  z <- backsolve(R, t(dev), transpose = TRUE)
  q <- colSums(z^2)
  -0.5 * (p * log(2 * pi) + 2 * sum(log(diag(R))) + q)
}

# Posterior matrix and per-row mixture logliks for data X (may contain NAs).
posterior_matrix <- function(mu_list, sigma_list, pi, X) {
  X <- as.matrix(X)
  N <- nrow(X)
  K <- length(pi)
  logd <- matrix(0, N, K)
  obs <- !is.na(X)
  pattern <- apply(obs, 1, function(r) paste0(as.integer(r), collapse = ""))
  for (pat in unique(pattern)) {
    rows <- which(pattern == pat)
    o <- obs[rows[1L], ]
    if (!any(o)) next  # all-missing rows contribute density 1 -> posterior = pi
    for (kk in seq_len(K)) {
      logd[rows, kk] <- ldmvnorm(X[rows, o, drop = FALSE],
                                 mu_list[[kk]][o],
                                 sigma_list[[kk]][o, o, drop = FALSE])
    }
  }
  lp <- sweep(logd, 2, log(pi), `+`)
  ll_rows <- logsumexp_rows(lp)
  post <- exp(lp - ll_rows)
  post[!is.finite(post)] <- 1 / K
  list(posterior = post, loglik_rows = ll_rows)
}

#' Posterior class probabilities of a fitted model
#'
#' @param fit A `fmmflow_fit` object from [fit_fmm_single()] or extracted
#'   from a [fit_fmm()] run.
#' @return An N-by-K matrix of posterior probabilities, columns in the
#'   fit's reporting class order.
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' head(posterior_probs(fit))
#' }
#' @export
posterior_probs <- function(fit) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  fit$posterior
}

#' Modal class assignment
#'
#' @inheritParams posterior_probs
#' @param ties Passed to [max.col()]; how to break posterior ties.
#' @return Integer vector of most likely class memberships (reporting order).
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' table(classify(fit))
#' }
#' @export
classify <- function(fit, ties = "first") {
  stopifnot(inherits(fit, "fmmflow_fit"))
  max.col(fit$posterior, ties.method = ties)
}

#' Augment data with classification results
#'
#' Returns the analyzed data together with the modal class, the maximum
#' posterior probability, and one posterior column per class -- the standard
#' export for downstream (e.g. three-step) analyses.
#'
#' @inheritParams posterior_probs
#' @param data Optional data frame to bind the results to. Must have the same
#'   number of rows as the analyzed data (after any rows dropped during
#'   fitting). Defaults to the analyzed indicator data stored in the fit.
#' @return A data frame with columns `.class`, `.prob_max`, and `.prob1` ...
#'   `.probK` appended.
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' head(fmm_augment(fit))
#' }
#' @export
fmm_augment <- function(fit, data = NULL) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  base <- data %||% fit$data
  if (nrow(base) != nrow(fit$posterior)) {
    stop("`data` has ", nrow(base), " rows but the fitted model analyzed ",
         nrow(fit$posterior), " rows.", call. = FALSE)
  }
  post <- fit$posterior
  out <- cbind(
    base,
    data.frame(
      .class = factor(classify(fit), levels = seq_len(fit$k)),
      .prob_max = apply(post, 1, max)
    )
  )
  probs <- as.data.frame(post)
  names(probs) <- paste0(".prob", seq_len(fit$k))
  cbind(out, probs)
}
