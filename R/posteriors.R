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
#' posterior probability, and one posterior column per class. These columns
#' are not the input of a three-step or BCH analysis: [classification_error()]
#' and [bch_weights()] return what those analyses need.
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

#' Classification error of a fitted model
#'
#' Assigning each observation to one class and then treating that class as
#' observed ignores classification error. The corrected three-step
#' (Vermunt, 2010) and BCH (Bolck, Croon, & Hagenaars, 2004) approaches
#' start from the quantities returned here, which describe how the assigned
#' class relates to the latent class.
#'
#' @inheritParams posterior_probs
#' @param assignment `"modal"` (default): each observation is assigned to
#'   its most likely class. `"proportional"`: each observation is assigned
#'   to every class in proportion to its posterior probabilities (Vermunt,
#'   2010).
#'
#' @return A list with
#'   * `n_assigned`: number of observations assigned to each class (for
#'     proportional assignment, the sums of the posterior probabilities);
#'   * `avg_posterior`: average posterior probability of each latent class
#'     (column) among the observations assigned to a class (row);
#'   * `D`: classification probabilities, the probability of being assigned
#'     to a class (column) given the latent class (row). Its diagonal is the
#'     probability of correct assignment;
#'   * `logits`: `log(D[c, s] / D[c, K])`, the logits with the last assigned
#'     class as reference. These are the values held fixed in the third step
#'     of the maximum-likelihood three-step approach.
#'
#'   Rows and columns follow the fit's reporting class order.
#'
#' @references
#' Bolck, A., Croon, M., & Hagenaars, J. (2004). Estimating latent structure
#' models with categorical variables: One-step versus three-step estimators.
#' *Political Analysis, 12*(1), 3-27.
#'
#' Vermunt, J. K. (2010). Latent class modeling with covariates: Two improved
#' three-step approaches. *Political Analysis, 18*(4), 450-469.
#' @seealso [bch_weights()]
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' classification_error(fit)$D
#' }
#' @export
classification_error <- function(fit, assignment = c("modal", "proportional")) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  assignment <- match.arg(assignment)
  post <- fit$posterior
  K <- ncol(post)
  # W: N x K, how each observation is assigned
  W <- if (assignment == "modal") {
    w <- matrix(0, nrow(post), K)
    w[cbind(seq_len(nrow(post)), max.col(post, ties.method = "first"))] <- 1
    w
  } else {
    post
  }
  nm <- paste0("class", seq_len(K))
  joint <- crossprod(post, W)                    # [latent, assigned]
  D <- joint / rowSums(joint)
  avg <- t(joint) / colSums(joint)               # [assigned, latent]
  avg[!is.finite(avg)] <- NA_real_
  logits <- log(D / D[, K])
  dimnames(D) <- dimnames(logits) <- list(latent = nm, assigned = nm)
  dimnames(avg) <- list(assigned = nm, latent = nm)
  list(n_assigned = stats::setNames(colSums(W), nm), avg_posterior = avg,
       D = D, logits = logits, assignment = assignment)
}

#' BCH weights of a fitted model
#'
#' The BCH approach (Bolck, Croon, & Hagenaars, 2004; Vermunt, 2010)
#' corrects an analysis of the assigned classes for classification error by
#' weighting: each observation enters the analysis of every class `c` with
#' the weight returned here. A class-specific quantity of an external
#' variable is then a weighted quantity, for example the class mean
#' `sum(w[, c] * z) / sum(w[, c])`. The weights are the rows of the
#' assignment matrix multiplied by the inverse of the classification
#' probability matrix `D` of [classification_error()]; they sum to one
#' within an observation and can be negative.
#'
#' @inheritParams classification_error
#' @return An N-by-K matrix of weights, columns in the fit's reporting class
#'   order.
#' @inherit classification_error references
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = "lpa",
#'                       starts = fmm_starts(4, 2, seed = 1))
#' w <- bch_weights(fit)
#' # class means of an external variable, corrected for classification error
#' z <- fmm_sim$y1
#' colSums(w * z) / colSums(w)
#' }
#' @export
bch_weights <- function(fit, assignment = c("modal", "proportional")) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  assignment <- match.arg(assignment)
  post <- fit$posterior
  K <- ncol(post)
  if (K == 1L) return(matrix(1, nrow(post), 1L, dimnames = list(NULL, "class1")))
  ce <- classification_error(fit, assignment)
  Dinv <- tryCatch(solve(ce$D), error = function(e) NULL)
  if (is.null(Dinv)) {
    stop("The classification probability matrix is singular (a class has no ",
         "assigned observations); BCH weights are not defined.", call. = FALSE)
  }
  W <- if (assignment == "modal") {
    w <- matrix(0, nrow(post), K)
    w[cbind(seq_len(nrow(post)), max.col(post, ties.method = "first"))] <- 1
    w
  } else {
    post
  }
  out <- W %*% Dinv
  colnames(out) <- paste0("class", seq_len(K))
  out
}
