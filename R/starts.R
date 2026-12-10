#' Control object for Mplus-style multiple random starts
#'
#' Mixture likelihoods are multimodal; replicating the best loglikelihood
#' from many perturbed starting-value sets is the standard defense against
#' local optima (the Mplus `STARTS` strategy). `fmm_starts()` bundles the
#' settings used by [fit_fmm()] and [fit_fmm_single()].
#'
#' Estimation runs in two search stages and a final pass. In the first
#' stage `n_initial` random starting-value sets are each run for a while;
#' in the second the best `n_final` of them are run to convergence, and the
#' number of them that end at the best loglikelihood is the replication
#' count. The
#' final pass starts the optimizer ('OpenMx') at the best solution and
#' produces the reported estimates; the information matrix and the standard
#' errors are then computed from the casewise scores (see
#' [fit_fmm_single()]).
#'
#' Two engines can run the search (`stage1`):
#'
#' * `"em"`: the EM algorithm. Its M-steps are in closed form for these
#'   models, so a start costs little: `em_iter` EM iterations in the first
#'   stage, and EM to convergence in the second, accelerated by SQUAREM
#'   (Varadhan & Roland, 2008) and stopped when an EM step no longer moves
#'   any parameter. A second-stage run that has not converged within
#'   `em_max_iter` EM steps is finished by the optimizer.
#' * `"optimizer"`: the optimizer itself, at full precision in both
#'   stages (default tolerances and a generous major-iteration ceiling;
#'   only standard errors are skipped). This is the search used by fmmflow
#'   0.1.x. A start costs many times more, because the optimizer
#'   differentiates the loglikelihood numerically.
#'
#' The default, `"auto"`, is the EM search.
#'
#' @param n_initial Number of stage-1 random starts (first Mplus `STARTS`
#'   number). Start 1 is always the unperturbed, k-means-anchored base set;
#'   the remaining starts rotate between exemplar, uniform-range, and
#'   perturbed k-means anchors. An anchor places the classes through their
#'   intercepts; for `fmm1` and `fmm2`, whose intercepts are invariant, it
#'   places them along the factor (factor means, and for the uniform anchor
#'   of `fmm2` the factor variances as well).
#' @param n_final Number of best random stage-1 solutions polished in stage
#'   2. Starts that are not random (see `nest_from` and `init` in
#'   [fit_fmm_single()]) are polished in addition and do not count toward
#'   replication.
#' @param iter_initial Major-iteration ceiling for first-stage runs of the
#'   optimizer engine (a floor of 500 is enforced; slow-converging basins
#'   must not be filtered out by a tight cap).
#' @param stage1 Search engine: `"auto"` (default), `"em"`, or
#'   `"optimizer"`; see above.
#' @param em_iter Number of EM iterations given to every start in the first
#'   stage.
#' @param em_max_iter Ceiling on EM steps in the second stage.
#'
#' @references
#' Varadhan, R., & Roland, C. (2008). Simple and globally convergent methods
#' for accelerating the convergence of any EM algorithm. *Scandinavian
#' Journal of Statistics, 35*(2), 335-353.
#' @param perturb Scale multiplier for random perturbation of starting values.
#' @param seed Master seed; per-start seeds are derived from it and logged, so
#'   any single start can be reproduced exactly.
#' @param try_hard If `TRUE` (default), a final pass that does not end with
#'   a converged optimizer status is repeated from its end point, at most
#'   twice. (Versions 0.1.x called [OpenMx::mxTryHard()] here, whose
#'   randomly perturbed restarts could take many minutes on a degenerate
#'   solution.)
#' @param ll_tol Tolerance used when counting how many final-stage starts
#'   replicated the best solution. It is applied to -2 times the
#'   loglikelihood, so the default of 0.001 corresponds to 0.0005 in
#'   loglikelihood units.
#' @param min_reps Number of random final-stage starts that must reach the
#'   best loglikelihood (within `ll_tol`) before a solution is flagged as
#'   replicated. The default of 3 follows Morin and Litalien (2019); it can
#'   only be met when `n_final` is at least `min_reps`.
#'
#' @return An object of class `fmm_starts`.
#' @examples
#' fmm_starts(n_initial = 24, n_final = 6, seed = 123)
#' @export
fmm_starts <- function(n_initial = 24L, n_final = 6L, iter_initial = 500L,
                       perturb = 0.5, seed = NULL, try_hard = TRUE,
                       ll_tol = 1e-3, min_reps = 3L,
                       stage1 = c("auto", "em", "optimizer"),
                       em_iter = 50L, em_max_iter = 3000L) {
  stage1 <- match.arg(stage1)
  em_iter <- as.integer(em_iter)
  em_max_iter <- as.integer(em_max_iter)
  n_initial <- as.integer(n_initial)
  n_final <- as.integer(n_final)
  iter_initial <- as.integer(iter_initial)
  min_reps <- as.integer(min_reps)
  stopifnot(n_initial >= 1L, n_final >= 1L, n_final <= n_initial,
            iter_initial >= 5L, perturb >= 0, ll_tol > 0, min_reps >= 1L,
            em_iter >= 1L, em_max_iter >= em_iter)
  structure(list(
    n_initial = n_initial, n_final = n_final, iter_initial = iter_initial,
    perturb = perturb, seed = if (is.null(seed)) NULL else as.integer(seed),
    try_hard = isTRUE(try_hard), ll_tol = ll_tol, min_reps = min_reps,
    stage1 = stage1, em_iter = em_iter, em_max_iter = em_max_iter
  ), class = "fmm_starts")
}

#' @export
print.fmm_starts <- function(x, ...) {
  cat("fmmflow multistart control: ", x$n_initial, " initial / ", x$n_final,
      " final starts, search = ", x$stage1 %||% "optimizer",
      ", perturb = ", x$perturb,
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
  if (isTRUE(plan$alpha_varying)) {
    # no class-specific intercepts to move: the exemplar rows give the
    # levels of the classes on the factor
    z <- rowMeans(scale(Xc)[rows, , drop = FALSE])
    v <- place_on_factor(v, z, X, indicators, info)
  }
  v
}

# Presets whose classes differ only through the distribution of the factor
# (fmm1, fmm2) have no class-specific intercepts for an anchor to move.
# Their classes are placed along the factor instead. `level` holds one value
# per class on the scale of the mean standardized indicator. Class 1, whose
# factor mean is fixed at 0, carries the intercepts; the factor means of the
# other classes are their distances from class 1, in units of the loadings
# currently in `v`.
place_on_factor <- function(v, level, X, indicators, info) {
  m <- vapply(X, function(col) mean(col, na.rm = TRUE), numeric(1))
  s <- vapply(X, function(col) stats::sd(col, na.rm = TRUE), numeric(1))
  sel_nu <- info$matrix == "nu" & is.na(info$class)
  j <- match(info$indicator[sel_nu], indicators)
  v[sel_nu] <- m[j] + s[j] * level[1L]
  sel_lam <- info$matrix == "lambda" & is.na(info$class)
  per_unit <- mean(v[sel_lam] / s[match(info$indicator[sel_lam], indicators)])
  if (!is.finite(per_unit) || abs(per_unit) < 1e-8) per_unit <- 0.5
  sel_alpha <- info$matrix == "alpha" & !is.na(info$class)
  v[sel_alpha] <- (level[info$class[sel_alpha]] - level[1L]) / per_unit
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
  if (isTRUE(plan$alpha_varying)) {
    # class levels drawn uniformly over the observed range of the mean
    # standardized indicator; free factor variances between 1/100 and 4
    # (log-uniform). The range reaches down to small values because, with
    # three or more classes, the highest likelihood of fmm2 is often at a
    # factor variance of zero. Starting near it does not guarantee that the
    # search finds that solution (see validation/26_fmm2_boundary.R)
    z <- rowMeans(scale(as.matrix(X)), na.rm = TRUE)
    r <- range(z[is.finite(z)])
    v <- place_on_factor(v, r[1L] + stats::runif(k) * (r[2L] - r[1L]), X,
                         indicators, info)
    sel_psi <- info$matrix == "psi" & !is.na(info$class)
    if (any(sel_psi)) {
      v[sel_psi] <- exp(stats::runif(sum(sel_psi), log(0.01), log(4)))
    }
  }
  v
}

# Starting values for a k-class model built from a fitted (k - 1)-class
# model: each class of the smaller model is split in two, in two ways. The
# k-class model contains the (k - 1)-class solution on the boundary of its
# parameter space, so a search that includes points next to that solution
# has starts from which it can climb above the loglikelihood of the smaller
# model. Used when consecutive class counts are fitted in one run and in
# every bootstrap draw of the likelihood ratio test.
#
# `fit0` is the fmmflow_fit of the (k - 1)-class model, `template` the named
# free-parameter vector of the k-class model. Returns a list of 2 (k - 1)
# named vectors. No random numbers are drawn.
nested_starts <- function(fit0, template, K, plan, indicators) {
  K0 <- K - 1L
  v0 <- OpenMx::omxGetParameters(fit0$mxmodel)
  par0 <- par_from_vector(v0, par_map(names(v0), K0, indicators))
  mapK <- par_map(names(template), K, indicators)
  J <- length(indicators)
  out <- list()
  for (cl in seq_len(K0)) for (variant in 1:2) {
    par <- list(
      nu = rbind(par0$nu, par0$nu[cl, ]),
      lambda = rbind(par0$lambda, par0$lambda[cl, ]),
      theta = rbind(par0$theta, par0$theta[cl, ]),
      alpha = c(par0$alpha, par0$alpha[cl]),
      psi = c(par0$psi, par0$psi[cl]),
      pi = c(par0$pi, par0$pi[cl] / 2))
    par$pi[cl] <- par0$pi[cl] / 2
    if (plan$nu_varying) {
      # variant 1 separates the halves in level (along the factor, or all
      # indicators up/down without one); variant 2 in shape (alternating)
      delta <- if (variant == 1L) {
        if (plan$factor) 0.5 * par0$lambda[cl, ] * sqrt(par0$psi[cl])
        else 0.5 * sqrt(par0$theta[cl, ])
      } else {
        0.5 * sqrt(par0$theta[cl, ]) * (-1)^(seq_len(J) + cl)
      }
      par$nu[K, ] <- par0$nu[cl, ] + delta
      par$nu[cl, ] <- par0$nu[cl, ] - delta
    } else {
      # classes differ only in the factor: separate the halves along it
      shift <- c(0.75, 1.5)[variant] * sqrt(par0$psi[cl])
      par$alpha[K] <- par0$alpha[cl] + shift
      if (cl > 1L) par$alpha[cl] <- par0$alpha[cl] - shift  # class 1 is fixed at 0
    }
    out[[length(out) + 1L]] <- vector_from_par(par, mapK, template)
  }
  out
}
