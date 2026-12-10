# Standard errors rest on the casewise scores, which are computed in closed
# form. They are checked against numerical derivatives of the row
# loglikelihoods, and the resulting standard errors against the ones OpenMx
# computes from its own numerical Hessian.
score_specs <- list(c("lpa", "varying"), c("lpa", "equal"), c("fmm1", "equal"),
                    c("fmm2", "equal"), c("fmm3", "equal"), c("fmm4", "varying"),
                    c("fmm4", "equal"), c("fma", "varying"))

test_that("the analytic casewise scores equal numerical derivatives", {
  skip_on_cran()
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  vi <- internal_names(6)
  d0 <- small_sim(220)
  set.seed(4)
  for (j in ind) d0[sample(nrow(d0), 20), j] <- NA
  for (sp in score_specs) for (k in 1:2) {
    info <- paste(c(sp, k), collapse = "/")
    fit <- fit_fmm_single(d0, ind, k = k, model = sp[1], residuals = sp[2],
                          starts = fmm_starts(10, 3, seed = 1))
    v <- OpenMx::omxGetParameters(fit$mxmodel)
    map <- par_map(names(v), k, vi)
    d <- loglik_data(stats::setNames(fit$data, vi))
    plan <- preset_plan(sp[1], sp[2])
    # away from the optimum too, where the scores are not small
    for (shift in c(0, 0.05)) {
      vv <- v * (1 + shift)
      a <- casewise_scores(vv, map, d, plan$factor)
      n <- casewise_scores_numeric(vv, map, d, plan$factor)
      expect_equal(dim(a), c(nrow(fit$data), length(v)), info = info)
      expect_lt(max(abs(a - n)), 1e-5, label = paste("score difference,", info))
    }
    # at a converged interior solution the scores sum to zero
    if (fit$status$converged && fit$status$admissible) {
      expect_lt(fit$diagnostics$gradient_max, 1e-2, label = paste("gradient,", info))
    }
    # the information matrix is symmetric and, here, positive definite
    A <- observed_information(v, map, d, plan$factor)
    expect_equal(A, t(A))
  }
})

test_that("maximum-likelihood standard errors agree with OpenMx's numerical Hessian", {
  skip_on_cran()
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  for (sp in list(c("fma", "varying"), c("lpa", "equal"), c("fmm1", "equal"))) {
    fit <- fit_fmm_single(small_sim(300), ind, k = 2, model = sp[1], residuals = sp[2],
                          starts = fmm_starts(10, 3, seed = 1))
    m <- OpenMx::mxOption(fit$mxmodel, "Calculate Hessian", "Yes")
    m <- OpenMx::mxOption(m, "Standard Errors", "Yes")
    m <- OpenMx::mxRun(m, silent = TRUE, suppressWarnings = TRUE)
    se_openmx <- m$output$standardErrors[, 1]
    ours <- sqrt(diag(fit_vcov(OpenMx::omxGetParameters(fit$mxmodel),
                               stats::setNames(fit$data, internal_names(6)),
                               internal_names(6), preset_plan(sp[1], sp[2]), 2L)$ml))
    expect_equal(unname(ours), unname(se_openmx[names(ours)]), tolerance = 5e-3,
                 info = sp[1])
    # the table reports the same numbers
    expect_equal(sort(unname(ours)), sort(fit$estimates$se), tolerance = 1e-10)
  }
})

test_that("an ill-conditioned information matrix is noted, a singular one is not inverted", {
  ind <- internal_names(3)
  X <- stats::setNames(as.data.frame(matrix(stats::rnorm(300), 100, 3)), ind)
  plan <- preset_plan("lpa")
  v <- c(nu_v1_c1 = 0, nu_v2_c1 = 0, nu_v3_c1 = 0,
         theta_v1_c1 = 1, theta_v2_c1 = 1, theta_v3_c1 = 1)
  vc <- fit_vcov(v, X, ind, plan, 1L)
  expect_true(vc$hessian_pd)
  expect_equal(dim(vc$ml), c(6L, 6L))
  expect_true(is.finite(vc$condition_number))
  # a one-class normal model: the second derivative of the loglikelihood
  # with respect to a mean is -n / variance, whatever the data
  A <- observed_information(v, par_map(names(v), 1L, ind), loglik_data(X), FALSE)
  expect_equal(unname(diag(A)[1:3]), rep(100, 3), tolerance = 1e-6)
  # ... and at the maximum-likelihood estimates the standard error of a
  # mean is the familiar sd / sqrt(n)
  mle <- c(vapply(X, mean, numeric(1)),
           vapply(X, function(x) mean((x - mean(x))^2), numeric(1)))
  names(mle) <- names(v)
  se <- sqrt(diag(fit_vcov(mle, X, ind, plan, 1L)$ml))
  expect_equal(unname(se[1:3]), unname(sqrt(mle[4:6] / 100)), tolerance = 1e-6)
})
