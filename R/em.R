# EM algorithm for the six presets: the first stage of the multistart search.
#
# The optimizer behind the final estimates (OpenMx) differentiates the
# loglikelihood numerically, which makes each start expensive. For these
# models the EM algorithm has M-steps in closed form: with the class and the
# factor score treated as missing data, every indicator is a weighted
# regression on the factor within classes. An EM iteration costs about as
# much as one evaluation of the loglikelihood, so many more starts can be
# screened in the same time. EM is used for the search only; the final
# estimates, their standard errors, and the diagnostics come from OpenMx,
# started at the best solution EM found.
#
# Parameters are held as the list returned by par_from_vector(). The same
# lower bounds apply as in the OpenMx model (theta_lbound, psi_lbound).

theta_lbound <- 1e-4
psi_lbound <- 1e-6

em_estep <- function(par, d, factor) {
  cd <- class_logdens(par, d, factor, moments = factor)
  lp <- cd$logd + rep(log(par$pi), each = nrow(d$Y))
  lli <- logsumexp_rows(lp)
  list(ll = sum(lli), R = exp(lp - lli), m = cd$m, s = cd$s)
}

# One M-step. `es` holds the posterior class probabilities R (N x K) and,
# with a factor, the posterior mean m and second moment s of the factor
# given the class (N x K). All sums run over the observed indicators only.
em_mstep <- function(par, es, d, plan) {
  R <- es$R
  K <- ncol(R)
  S0 <- crossprod(R, d$M)          # sum of weights, by class and indicator
  Sy <- crossprod(R, d$Y)
  Syy <- crossprod(R, d$Y * d$Y)
  if (plan$factor) {
    Rm <- R * es$m
    Sf <- crossprod(Rm, d$M)
    Sff <- crossprod(R * es$s, d$M)
    Syf <- crossprod(Rm, d$Y)
    if (plan$nu_varying && plan$lambda_varying) {
      # a separate regression of each indicator on the factor in each class
      lam <- (S0 * Syf - Sf * Sy) / (S0 * Sff - Sf^2)
      nu <- (Sy - lam * Sf) / S0
    } else if (plan$nu_varying) {
      # one slope per indicator, class-specific intercepts; classes are
      # weighted by the inverse of their current residual variance
      W <- 1 / par$theta
      l <- colSums(W * (Syf - Sy * Sf / S0)) / colSums(W * (Sff - Sf^2 / S0))
      lam <- matrix(l, K, length(l), byrow = TRUE)
      nu <- (Sy - lam * Sf) / S0
    } else {
      # one regression per indicator, pooled over classes
      s0 <- colSums(S0); sy <- colSums(Sy); sf <- colSums(Sf)
      l <- (s0 * colSums(Syf) - sf * sy) / (s0 * colSums(Sff) - sf^2)
      lam <- matrix(l, K, length(l), byrow = TRUE)
      nu <- matrix((sy - l * sf) / s0, K, length(l), byrow = TRUE)
    }
    resid <- Syy - 2 * nu * Sy - 2 * lam * Syf + nu^2 * S0 +
      2 * nu * lam * Sf + lam^2 * Sff
  } else {
    lam <- par$lambda
    nu <- Sy / S0
    resid <- Syy - 2 * nu * Sy + nu^2 * S0
  }
  theta <- if (plan$theta_varying) {
    resid / S0
  } else {
    matrix(colSums(resid) / colSums(S0), K, ncol(resid), byrow = TRUE)
  }
  theta[] <- pmax(theta, theta_lbound)

  alpha <- par$alpha
  psi <- par$psi
  nk <- colSums(R)
  if (plan$factor && K > 1L) {
    if (plan$alpha_varying) alpha[-1L] <- (colSums(R * es$m) / nk)[-1L]
    if (plan$psi_varying) {
      N <- nrow(R)
      dev2 <- es$s - 2 * es$m * rep(alpha, each = N) + rep(alpha^2, each = N)
      psi[-1L] <- pmax((colSums(R * dev2) / nk)[-1L], psi_lbound)
    }
  }
  list(nu = nu, lambda = lam, theta = theta, alpha = alpha, psi = psi,
       pi = nk / sum(nk))
}

# Run EM to convergence with SQUAREM acceleration (Varadhan & Roland, 2008).
#
# Plain EM converges linearly, and slowly when classes overlap or a model
# has more classes than the data support. SQUAREM uses two EM steps to
# extrapolate along the direction EM is moving, follows the extrapolated
# point by one EM step, and falls back to the plain EM point whenever the
# extrapolation lowers the loglikelihood, so the sequence stays monotone.
# The run has converged when one EM step no longer moves any parameter:
# the change of every parameter is below `tol` relative to 1 plus its size,
# which is an absolute criterion for a parameter near zero. A variance that
# is still creeping toward its lower bound can therefore pass; the final
# optimizer pass and its first-order check (newton_gain()) deal with that.
#
# `map` and `template` give the vector form of the parameters
# (par_from_vector / vector_from_par), in which the extrapolation is done;
# variances are kept at or above their lower bounds. `max_iter` counts EM
# steps. Returns the same list as em_run().
em_run_accelerated <- function(par, d, plan, max_iter, map, template,
                               tol = 1e-8) {
  lower <- rep(-Inf, length(template))
  lower[c(map$theta$shared, map$theta$own)] <- theta_lbound
  lower[map$psi$own] <- psi_lbound
  step <- function(p) {
    es <- em_estep(p, d, plan$factor)
    list(ll = es$ll, par = if (is.finite(es$ll)) em_mstep(p, es, d, plan) else NULL)
  }
  fail <- function(p, n) list(par = p, ll = -Inf, iter = n, converged = FALSE)
  finite_par <- function(p) !is.null(p) && all(is.finite(unlist(p)))

  s0 <- step(par)                        # loglikelihood at par, and the EM point after it
  n <- 1L
  p0 <- par
  repeat {
    if (!is.finite(s0$ll) || !finite_par(s0$par)) return(fail(p0, n))
    p1 <- s0$par
    s1 <- step(p1)
    n <- n + 1L
    if (!is.finite(s1$ll) || !finite_par(s1$par)) return(fail(p1, n))
    v0 <- vector_from_par(p0, map, template)
    v1 <- vector_from_par(p1, map, template)
    r <- v1 - v0
    if (max(abs(r) / (1 + abs(v0))) < tol) {
      return(list(par = p1, ll = s1$ll, iter = n, converged = TRUE))
    }
    if (n >= max_iter) {
      return(list(par = p1, ll = s1$ll, iter = n, converged = FALSE))
    }
    p2 <- s1$par
    q <- (vector_from_par(p2, map, template) - v1) - r
    accepted <- FALSE
    if (sum(q^2) > 0) {
      alpha <- min(-1, -sqrt(sum(r^2) / sum(q^2)))
      vx <- pmax(v0 - 2 * alpha * r + alpha^2 * q, lower)
      sx <- step(par_from_vector(vx, map))
      n <- n + 1L
      # keep the extrapolated point only if its loglikelihood is no lower
      # than that of the first of the two EM points behind it, so that the
      # sequence of accepted points never decreases
      if (is.finite(sx$ll) && finite_par(sx$par) && sx$ll >= s1$ll) {
        p0 <- sx$par
        accepted <- TRUE
      }
    }
    if (!accepted) p0 <- p2
    s0 <- step(p0)
    n <- n + 1L
  }
}

# Run plain EM from `par` for at most `max_iter` iterations. Convergence is
# judged by Aitken's criterion: the loglikelihood the sequence is heading
# for is extrapolated from the last three values, and the run stops when
# that limit is within `tol` of the current value. A plain "small increase"
# rule would stop slowly converging runs too early. Used for the short
# first-stage runs; the second stage uses em_run_accelerated().
em_run <- function(par, d, plan, max_iter, tol = 1e-7) {
  ll_prev <- ll_prev2 <- NA_real_
  converged <- FALSE
  ll <- -Inf
  for (it in seq_len(max_iter)) {
    es <- em_estep(par, d, plan$factor)
    ll <- es$ll
    if (!is.finite(ll)) {
      return(list(par = par, ll = -Inf, iter = it, converged = FALSE))
    }
    if (it >= 3L) {
      step <- ll - ll_prev
      if (abs(step) < 1e-13 * abs(ll)) {
        converged <- TRUE
      } else {
        rate <- step / (ll_prev - ll_prev2)
        if (is.finite(rate) && rate >= 0 && rate < 1 &&
            abs(step * rate / (1 - rate)) < tol) converged <- TRUE
      }
    }
    if (converged) break
    ll_prev2 <- ll_prev
    ll_prev <- ll
    par <- em_mstep(par, es, d, plan)
  }
  if (!converged) ll <- em_estep(par, d, plan$factor)$ll
  if (!is.finite(ll)) ll <- -Inf
  list(par = par, ll = ll, iter = it, converged = converged)
}

# Which search runs the first two stages. "auto" is EM for every preset.
# EM converges slowly when the classes differ only through the distribution
# of the factor (fmm1, fmm2); the ceiling on second-stage EM iterations then
# hands such runs to the optimizer, which finishes them.
search_engine <- function(stage1, plan) {
  if (stage1 == "auto") "em" else stage1
}
