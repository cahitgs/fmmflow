# The loglikelihood of the six presets as a plain R function of the free
# parameter vector, written independently of the OpenMx model.
#
# Model in class k:  y = nu_k + lambda_k f + e,  f ~ N(alpha_k, psi_k),
# e ~ N(0, diag(theta_k)), so that y | k ~ N(nu_k + lambda_k alpha_k,
# psi_k lambda_k lambda_k' + diag(theta_k)). A row with missing indicators
# contributes the density of its observed indicators (FIML); because the
# residual covariance matrix is diagonal, that density has the closed form
# used below and all rows are handled at once, whatever their pattern.
#
# Three things rest on it: (1) the gradient and the observed information at
# the estimates, and from them the standard errors and the diagnostics of
# the solution; (2) the casewise scores needed for robust (sandwich)
# standard errors; (3) a check of the fitted OpenMx model, since the two
# codes share nothing but the parameter labels.

# Positions of the free parameters in the K x J parameter matrices. `labels`
# are the internal parameter labels; a label without a class suffix is a
# parameter held equal across classes.
par_map <- function(labels, K, indicators) {
  info <- parse_labels(labels, indicators)
  col <- match(info$indicator, indicators)
  part <- function(mat) {
    idx <- which(info$matrix %in% mat)
    shared <- is.na(info$class[idx])
    list(shared = idx[shared], shared_col = col[idx[shared]],
         own = idx[!shared],
         own_rc = cbind(info$class[idx[!shared]], col[idx[!shared]]),
         own_class = info$class[idx[!shared]])
  }
  list(K = K, J = length(indicators), nu = part("nu"), lambda = part("lambda"),
       theta = part("theta"), alpha = part("alpha"), psi = part("psi"),
       logitpi = part("logitpi"))
}

# Free parameter vector -> list of parameter matrices. Fixed values are the
# identification constraints: factor mean 0, factor variance 1, last class
# as the reference of the class-weight logits.
par_from_vector <- function(v, map) {
  K <- map$K; J <- map$J
  fill <- function(p, default) {
    out <- matrix(default, K, J)
    if (length(p$shared)) out[, p$shared_col] <- rep(v[p$shared], each = K)
    if (length(p$own)) out[p$own_rc] <- v[p$own]
    out
  }
  alpha <- numeric(K); psi <- rep(1, K); lg <- numeric(K)
  alpha[map$alpha$own_class] <- v[map$alpha$own]
  psi[map$psi$own_class] <- v[map$psi$own]
  lg[map$logitpi$own_class] <- v[map$logitpi$own]
  list(nu = fill(map$nu, 0), lambda = fill(map$lambda, 0),
       theta = fill(map$theta, 1), alpha = alpha, psi = psi, pi = softmax(lg))
}

# List of parameter matrices -> free parameter vector with the names and
# order of `template`. A parameter held equal across classes is read from
# the first class.
vector_from_par <- function(par, map, template) {
  v <- template
  take <- function(p, m) {
    if (length(p$shared)) v[p$shared] <<- m[1L, p$shared_col]
    if (length(p$own)) v[p$own] <<- m[p$own_rc]
  }
  take(map$nu, par$nu); take(map$lambda, par$lambda); take(map$theta, par$theta)
  v[map$alpha$own] <- par$alpha[map$alpha$own_class]
  v[map$psi$own] <- par$psi[map$psi$own_class]
  v[map$logitpi$own] <- log(par$pi[map$logitpi$own_class] / par$pi[map$K])
  v
}

# Data in the form the likelihood uses: missing values set to zero and
# masked, so that sums over the observed indicators are matrix products.
loglik_data <- function(X) {
  Y <- as.matrix(X)
  M <- (!is.na(Y)) * 1
  Y[is.na(Y)] <- 0
  list(Y = Y, M = M, nobs = rowSums(M))
}

# Log density of every row under every class (N x K). With `moments = TRUE`
# the posterior mean and second moment of the factor are returned as well.
class_logdens <- function(par, d, factor, moments = FALSE) {
  N <- nrow(d$Y); K <- length(par$pi)
  logd <- matrix(0, N, K)
  m <- s <- if (moments) matrix(0, N, K) else NULL
  for (k in seq_len(K)) {
    th <- par$theta[k, ]
    mu <- par$nu[k, ] + par$lambda[k, ] * par$alpha[k]
    D <- (d$Y - rep(mu, each = N)) * d$M
    Q <- drop((D * D) %*% (1 / th))
    ldet <- drop(d$M %*% log(th))
    if (factor) {
      lam <- par$lambda[k, ]; psi <- par$psi[k]
      A <- drop(d$M %*% (lam^2 / th))
      B <- drop(D %*% (lam / th))
      v <- 1 / (1 / psi + A)
      logd[, k] <- -0.5 * (d$nobs * log(2 * pi) + ldet + log1p(psi * A) + Q - v * B^2)
      if (moments) {
        m[, k] <- par$alpha[k] + v * B
        s[, k] <- v + m[, k]^2
      }
    } else {
      logd[, k] <- -0.5 * (d$nobs * log(2 * pi) + ldet + Q)
    }
  }
  list(logd = logd, m = m, s = s)
}

# Loglikelihood of each row under the mixture.
row_loglik <- function(par, d, factor) {
  lp <- class_logdens(par, d, factor)$logd +
    rep(log(par$pi), each = nrow(d$Y))
  logsumexp_rows(lp)
}

# Casewise scores: derivatives of the row loglikelihoods with respect to the
# free parameters (N x p), in closed form.
#
# By Fisher's identity the score of the observed-data loglikelihood is the
# conditional expectation, given the data, of the score of the complete-data
# loglikelihood, in which the class and the factor score are known. The
# complete-data score is that of a regression of each indicator on the
# factor, so with the posterior class probabilities r and the posterior
# first and second moments m and s of the factor, for an observed indicator
# j of a row in class k:
#   d/d nu     = r (y - nu - lambda m) / theta
#   d/d lambda = r ((y - nu) m - lambda s) / theta
#   d/d theta  = r (-1 / (2 theta) + E(e^2) / (2 theta^2)),
#                E(e^2) = (y - nu)^2 - 2 lambda (y - nu) m + lambda^2 s
#   d/d alpha  = r (m - alpha) / psi
#   d/d psi    = r (-1 / (2 psi) + (s - 2 alpha m + alpha^2) / (2 psi^2))
#   d/d logit  = r - pi
# A parameter held equal across classes collects the contributions of all
# classes; a missing indicator contributes nothing.
casewise_scores <- function(v, map, d, factor) {
  par <- par_from_vector(v, map)
  K <- map$K
  N <- nrow(d$Y)
  cd <- class_logdens(par, d, factor, moments = factor)
  lp <- cd$logd + rep(log(par$pi), each = N)
  R <- exp(lp - logsumexp_rows(lp))
  g_nu <- g_lambda <- g_theta <- vector("list", K)
  g_alpha <- g_psi <- matrix(0, N, K)
  for (k in seq_len(K)) {
    theta <- rep(par$theta[k, ], each = N)
    Yc <- (d$Y - rep(par$nu[k, ], each = N)) * d$M
    w <- R[, k]
    if (factor) {
      lam <- rep(par$lambda[k, ], each = N)
      m <- cd$m[, k]
      s <- cd$s[, k]
      g_nu[[k]] <- w * (Yc - m * lam * d$M) / theta
      g_lambda[[k]] <- w * (Yc * m - s * lam * d$M) / theta
      e2 <- Yc^2 - 2 * Yc * m * lam + s * lam^2 * d$M
      g_theta[[k]] <- w * (-d$M / (2 * theta) + e2 / (2 * theta^2))
      alpha <- par$alpha[k]
      psi <- par$psi[k]
      g_alpha[, k] <- w * (m - alpha) / psi
      g_psi[, k] <- w * (-1 / (2 * psi) + (s - 2 * alpha * m + alpha^2) / (2 * psi^2))
    } else {
      g_nu[[k]] <- w * Yc / theta
      g_theta[[k]] <- w * (-d$M / (2 * theta) + Yc^2 / (2 * theta^2))
    }
  }
  S <- matrix(0, N, length(v), dimnames = list(NULL, names(v)))
  put <- function(part, g) {
    if (length(part$shared)) {
      S[, part$shared] <<- Reduce(`+`, g)[, part$shared_col, drop = FALSE]
    }
    for (i in seq_along(part$own)) {
      S[, part$own[i]] <<- g[[part$own_rc[i, 1L]]][, part$own_rc[i, 2L]]
    }
  }
  put(map$nu, g_nu)
  put(map$theta, g_theta)
  if (factor) put(map$lambda, g_lambda)
  if (length(map$alpha$own)) S[, map$alpha$own] <- g_alpha[, map$alpha$own_class]
  if (length(map$psi$own)) S[, map$psi$own] <- g_psi[, map$psi$own_class]
  if (length(map$logitpi$own)) {
    S[, map$logitpi$own] <- R[, map$logitpi$own_class, drop = FALSE] -
      rep(par$pi[map$logitpi$own_class], each = N)
  }
  S
}

# The same scores by central differences of the row loglikelihoods. Slower
# and less accurate; kept as a check on the closed forms above.
casewise_scores_numeric <- function(v, map, d, factor) {
  p <- length(v)
  h <- 1e-5 * pmax(abs(v), 1e-2)
  S <- matrix(0, nrow(d$Y), p, dimnames = list(NULL, names(v)))
  for (j in seq_len(p)) {
    up <- v; up[j] <- v[j] + h[j]
    dn <- v; dn[j] <- v[j] - h[j]
    S[, j] <- (row_loglik(par_from_vector(up, map), d, factor) -
                 row_loglik(par_from_vector(dn, map), d, factor)) / (2 * h[j])
  }
  S
}

# Observed information: minus the matrix of second derivatives of the
# loglikelihood, obtained by central differences of the analytic gradient.
# Differentiating an exact gradient once loses far less accuracy than
# differentiating the loglikelihood twice, which matters when the matrix is
# ill-conditioned.
observed_information <- function(v, map, d, factor) {
  p <- length(v)
  h <- 1e-5 * pmax(abs(v), 1e-2)
  A <- matrix(0, p, p, dimnames = list(names(v), names(v)))
  for (j in seq_len(p)) {
    up <- v; up[j] <- v[j] + h[j]
    dn <- v; dn[j] <- v[j] - h[j]
    A[, j] <- -(colSums(casewise_scores(up, map, d, factor)) -
                  colSums(casewise_scores(dn, map, d, factor))) / (2 * h[j])
  }
  (A + t(A)) / 2
}

# Gradient, information, and the two covariance matrices at the estimates.
#
# With A the observed information and B the sum over rows of the outer
# products of the casewise scores, the maximum-likelihood covariance matrix
# is inv(A) and the robust (sandwich) one is inv(A) B inv(A), the estimator
# Mplus reports under ESTIMATOR = MLR. The sandwich corrects the standard
# errors for a model that does not hold exactly; it does not correct the
# estimates. `scaling` is trace(inv(A) B) / p, the scaling correction factor
# of the loglikelihood.
#
# Two checks. The information matrix counts as positive definite when its
# smallest eigenvalue is positive and not negligible next to the largest.
# The outer-product matrix B is judged relative to A, through the
# eigenvalues of inv(A) B: they are all near 1 when the model holds, and one
# at zero is a direction in which the scores carry no information, so that
# the sandwich gives a standard error of zero there. That happens when a
# class has too few members to estimate its own parameters (Mplus warns of
# a "non-positive definite first-order derivative product matrix").
fit_vcov <- function(v, X, indicators, plan, k) {
  p <- length(v)
  na <- matrix(NA_real_, p, p, dimnames = list(names(v), names(v)))
  out <- list(ml = na, robust = na, scaling = NA_real_,
              gradient = stats::setNames(rep(NA_real_, p), names(v)),
              information = NULL, hessian_pd = NA, scores_pd = NA,
              condition_number = NA_real_)
  map <- par_map(names(v), k, indicators)
  d <- loglik_data(X)
  S <- tryCatch(casewise_scores(v, map, d, plan$factor), error = function(e) NULL)
  if (is.null(S) || any(!is.finite(S))) return(out)
  out$gradient <- colSums(S)
  A <- tryCatch(observed_information(v, map, d, plan$factor), error = function(e) NULL)
  if (is.null(A) || any(!is.finite(A))) return(out)
  out$information <- A
  ev <- eigen(A, symmetric = TRUE, only.values = TRUE)$values
  out$hessian_pd <- min(ev) > 1e-12 * max(abs(ev))
  if (!out$hessian_pd) return(out)
  out$condition_number <- max(ev) / min(ev)
  Ainv <- solve(A)
  Ainv <- (Ainv + t(Ainv)) / 2
  B <- crossprod(S)
  robust <- Ainv %*% B %*% Ainv
  out$ml <- Ainv
  out$robust <- (robust + t(robust)) / 2
  out$scaling <- sum(diag(Ainv %*% B)) / p
  U <- tryCatch(chol(Ainv), error = function(e) NULL)
  if (!is.null(U)) {
    evb <- eigen(U %*% B %*% t(U), symmetric = TRUE, only.values = TRUE)$values
    out$scores_pd <- min(evb) > 1e-8 * max(evb)
  }
  out
}

# Parameters at their lower bound (only variances have one).
at_lower_bound <- function(pars, lb) {
  lb <- lb[names(pars)]
  out <- !is.na(lb) & (pars - lb) <= 1e-6 * pmax(1, abs(lb)) + 1e-6 * abs(lb)
  names(out) <- names(pars)
  out
}

# How far a point is from a stationary point of the loglikelihood, in
# loglikelihood units. With gradient g and observed information A, one
# Newton step raises the loglikelihood by about g' inv(A) g / 2. A status
# code of the optimizer does not guarantee that this is zero: the optimizer
# differentiates numerically and can stop while a variance is still moving
# toward its bound. Parameters at a bound are left out, because their
# gradient need not vanish. NA when the information matrix is unavailable or
# not positive definite (`vc` is the list returned by fit_vcov()).
newton_gain <- function(vc, at_bound) {
  g <- vc$gradient
  A <- vc$information
  if (is.null(A) || !isTRUE(vc$hessian_pd) || !length(g) || anyNA(g)) return(NA_real_)
  free <- !at_bound[names(g)]
  if (!any(free)) return(0)
  out <- tryCatch(
    0.5 * sum(g[free] * solve(A[free, free, drop = FALSE], g[free])),
    error = function(e) NA_real_)
  if (is.finite(out)) max(out, 0) else NA_real_
}
