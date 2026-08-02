#' Control object for Mplus-style multiple random starts
#'
#' Mixture likelihoods are multimodal; replicating the best loglikelihood
#' from many perturbed starting-value sets is the standard defense against
#' local optima (the Mplus `STARTS` strategy). `fmm_starts()` bundles the
#' settings used by [fit_fmm()] and [fit_fmm_single()].
#'
#' Estimation runs in two stages: `n_initial` perturbed starts are run at
#' full optimizer precision (default tolerances and a generous
#' major-iteration ceiling; only standard errors are skipped), then the
#' best `n_final` solutions are polished to full convergence, and standard
#' errors are computed once for the winner. Stage-1 runs are deliberately
#' not tolerance-loosened: near wide-variance basins the surface is flat,
#' and early stopping would rank those starts badly and filter the global
#' optimum out of stage 2.
#'
#' @param n_initial Number of stage-1 random starts (first Mplus `STARTS`
#'   number). Start 1 is always the unperturbed, k-means-anchored base set;
#'   the remaining starts rotate between exemplar, uniform-range, and
#'   perturbed k-means anchors.
#' @param n_final Number of best stage-1 solutions polished in stage 2.
#' @param iter_initial Major-iteration ceiling for stage-1 runs (a floor of
#'   500 is enforced; slow-converging basins must not be filtered out by a
#'   tight cap).
#' @param perturb Scale multiplier for random perturbation of starting values.
#' @param seed Master seed; per-start seeds are derived from it and logged, so
#'   any single start can be reproduced exactly.
#' @param try_hard If `TRUE`, run [OpenMx::mxTryHard()] on the winner when no
#'   start converged cleanly.
#' @param ll_tol Tolerance used when counting how many final-stage starts
#'   replicated the best -2 loglikelihood.
#'
#' @return An object of class `fmm_starts`.
#' @examples
#' fmm_starts(n_initial = 24, n_final = 6, seed = 123)
#' @export
fmm_starts <- function(n_initial = 24L, n_final = 6L, iter_initial = 500L,
                       perturb = 0.5, seed = NULL, try_hard = TRUE,
                       ll_tol = 1e-3) {
  n_initial <- as.integer(n_initial)
  n_final <- as.integer(n_final)
  iter_initial <- as.integer(iter_initial)
  stopifnot(n_initial >= 1L, n_final >= 1L, n_final <= n_initial,
            iter_initial >= 5L, perturb >= 0, ll_tol > 0)
  structure(list(
    n_initial = n_initial, n_final = n_final, iter_initial = iter_initial,
    perturb = perturb, seed = if (is.null(seed)) NULL else as.integer(seed),
    try_hard = isTRUE(try_hard), ll_tol = ll_tol
  ), class = "fmm_starts")
}

#' @export
print.fmm_starts <- function(x, ...) {
  cat("fmmflow multistart control: ", x$n_initial, " initial / ", x$n_final,
      " final starts, perturb = ", x$perturb,
      if (!is.null(x$seed)) paste0(", seed = ", x$seed) else "", "\n", sep = "")
  invisible(x)
}

# k-means-anchored base starting values. Returns a list of per-class value
# lists (nu, theta, lambda, psi, alpha). Column means are imputed only for
# the k-means input; model fitting itself uses FIML on the raw data.
base_values <- function(x, k, plan, seed) {
  x <- as.matrix(x)
  J <- ncol(x)
  ximp <- x
  for (j in seq_len(J)) {
    nas <- is.na(ximp[, j])
    if (any(nas)) ximp[nas, j] <- mean(ximp[, j], na.rm = TRUE)
  }
  col_mean <- colMeans(ximp)
  col_var <- apply(ximp, 2, stats::var)
  col_sd <- sqrt(col_var)

  if (k == 1L) {
    centers <- matrix(col_mean, nrow = 1)
    wvar <- col_var
    cluster <- rep(1L, nrow(ximp))
  } else {
    km <- tryCatch({
      set.seed(seed)
      stats::kmeans(ximp, centers = k, nstart = 10L, iter.max = 100L)
    }, error = function(e) NULL)
    if (is.null(km)) {
      probs <- seq_len(k) / (k + 1)
      centers <- t(vapply(probs, function(p) {
        apply(ximp, 2, stats::quantile, probs = p)
      }, numeric(J)))
      cluster <- rep(seq_len(k), length.out = nrow(ximp))
    } else {
      ord <- order(km$centers[, 1])
      centers <- km$centers[ord, , drop = FALSE]
      cluster <- match(km$cluster, ord)
    }
    # pooled within-cluster variance per indicator
    wvar <- vapply(seq_len(J), function(j) {
      v <- tapply(ximp[, j], cluster, stats::var)
      w <- tabulate(cluster, nbins = k)
      keep <- !is.na(v)
      if (!any(keep)) return(col_var[j])
      stats::weighted.mean(v[keep], w[keep])
    }, numeric(1))
    wvar[!is.finite(wvar) | wvar <= 0] <- col_var[!is.finite(wvar) | wvar <= 0]
  }

  # standardized average score per class, class 1 shifted to 0 (base for
  # class-varying factor means in fmm1/fmm2)
  zbar <- vapply(seq_len(k), function(ci) {
    rows <- cluster == ci
    if (!any(rows)) return(0)
    mean(scale(ximp)[rows, , drop = FALSE])
  }, numeric(1))
  zbar <- zbar - zbar[1L]

  lapply(seq_len(k), function(ci) {
    theta_base <- if (plan$factor) pmax(0.5 * wvar, 0.05 * col_var) else wvar
    list(
      nu = if (plan$nu_varying) as.numeric(centers[ci, ]) else col_mean,
      theta = as.numeric(theta_base),
      lambda = as.numeric(0.5 * col_sd),
      psi = 1,
      alpha = zbar[ci]
    )
  })
}

# Perturbation scales per free parameter, derived from its label. Mean-like
# parameters are perturbed additively (scaled by the indicator SD);
# variance-like parameters multiplicatively so they respect their bounds.
perturbation_scales <- function(par_labels, indicators, sds) {
  info <- parse_labels(par_labels, indicators)
  ind_sd <- sds[match(info$indicator, indicators)]
  ind_sd[is.na(ind_sd)] <- mean(sds)
  additive <- numeric(length(par_labels))
  additive[info$matrix == "lambda"] <- 0.3
  additive[info$matrix == "nu"] <- ind_sd[info$matrix == "nu"]
  additive[info$matrix == "alpha"] <- 0.5
  additive[info$matrix == "logitpi"] <- 0.5
  multiplicative <- info$matrix %in% c("theta", "psi")
  list(additive = additive, multiplicative = multiplicative)
}

make_start_values <- function(base_pars, scales, perturb) {
  u <- stats::runif(length(base_pars), -1, 1)
  v <- base_pars
  add <- !scales$multiplicative
  v[add] <- v[add] + u[add] * scales$additive[add] * perturb
  v[!add] <- v[!add] * exp(u[!add] * perturb)
  v
}

# Alternative start anchor: class means at k randomly drawn complete rows
# ("random exemplar" initialization) and residual variances at the overall
# column variances. k-means anchors are biased toward compact spherical
# clusters; exemplar anchors reach solutions with wide-variance classes,
# so the two are alternated across random starts.
exemplar_values <- function(base_pars, X, k, indicators, plan) {
  v <- base_pars
  Xc <- as.matrix(X[stats::complete.cases(X), , drop = FALSE])
  if (nrow(Xc) < k) return(v)
  info <- parse_labels(names(v), indicators)
  rows <- sample.int(nrow(Xc), k)
  col_var <- apply(Xc, 2, stats::var)

  sel_nu <- info$matrix == "nu" & !is.na(info$class)
  if (any(sel_nu)) {
    v[sel_nu] <- Xc[cbind(rows[info$class[sel_nu]],
                          match(info$indicator[sel_nu], indicators))]
  }
  sel_th <- info$matrix == "theta"
  if (any(sel_th)) {
    th <- col_var[match(info$indicator[sel_th], indicators)]
    v[sel_th] <- if (plan$factor) 0.5 * th else th
  }
  sel_pi <- info$matrix == "logitpi"
  v[sel_pi] <- 0
  v
}

# Third anchor type: class means drawn uniformly over each indicator's
# observed range (the Mplus random-starts strategy). Reaches basins that
# neither k-means nor exemplar anchors cover, e.g. solutions with strongly
# overlapping wide- and narrow-variance classes.
uniform_values <- function(base_pars, X, k, indicators, plan) {
  v <- base_pars
  info <- parse_labels(names(v), indicators)
  rng <- vapply(X, function(col) range(col, na.rm = TRUE), numeric(2))
  col_var <- vapply(X, function(col) stats::var(col, na.rm = TRUE), numeric(1))

  sel_nu <- info$matrix == "nu" & !is.na(info$class)
  if (any(sel_nu)) {
    j <- match(info$indicator[sel_nu], indicators)
    v[sel_nu] <- rng[1L, j] + stats::runif(sum(sel_nu)) * (rng[2L, j] - rng[1L, j])
  }
  sel_th <- info$matrix == "theta"
  if (any(sel_th)) {
    th <- col_var[match(info$indicator[sel_th], indicators)]
    if (plan$factor) th <- 0.5 * th
    v[sel_th] <- th * exp(stats::runif(sum(sel_th), -1, 1))
  }
  v[info$matrix == "logitpi"] <- 0
  v
}
