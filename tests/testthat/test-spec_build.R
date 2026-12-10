test_that("k = 1 LPA loglikelihood equals the closed form", {
  skip_if_no_openmx()
  d <- small_sim(150)
  ind <- paste0("y", 1:6)
  fit <- fit_fmm_single(d, ind, k = 1, model = "lpa", starts = tiny_starts())
  x <- as.matrix(d[ind])
  n <- nrow(x)
  ll_closed <- sum(vapply(seq_len(ncol(x)), function(j) {
    mu <- mean(x[, j])
    sd_mle <- sqrt(sum((x[, j] - mu)^2) / n)
    sum(stats::dnorm(x[, j], mu, sd_mle, log = TRUE))
  }, numeric(1)))
  expect_equal(fit$loglik, ll_closed, tolerance = 1e-6)
  expect_equal(fit$npar, 12)
  expect_equal(fit$weights, 1)
  expect_true(all(fit$posterior == 1))
})

test_that("k = 1 factor model runs and is identified", {
  skip_if_no_openmx()
  d <- small_sim(150)
  fit <- fit_fmm_single(d, paste0("y", 1:6), k = 1, model = "fma",
                        starts = tiny_starts())
  expect_equal(fit$npar, 18)
  expect_true(fit$status$ok)
  expect_true(is.na(fit$indices["entropy"]))
})

test_that("listwise deletion and FIML both work with missing data", {
  skip_if_no_openmx()
  d <- small_sim(200)
  d$y1[1:15] <- NA
  ind <- paste0("y", 1:6)
  f_fiml <- fit_fmm_single(d, ind, k = 2, model = "lpa",
                           starts = tiny_starts())
  expect_equal(f_fiml$n, 200)
  f_lw <- fit_fmm_single(d, ind, k = 2, model = "lpa",
                         starts = tiny_starts(), na_action = "listwise")
  expect_equal(f_lw$n, 185)
  expect_equal(nrow(f_fiml$posterior), 200)
})

test_that("the factor is reflected so that its loadings sum to a positive number", {
  ind <- c("y1", "y2", "y3")
  # invariant loadings with free factor means (fmm1): one reflection for all
  # classes, and the factor means change sign with the loadings
  plan <- preset_plan("fmm1")
  pars <- c(lambda_y1 = -0.8, lambda_y2 = -0.7, lambda_y3 = 0.1,
            alpha_c2 = 1.5, nu_y1 = 3, theta_y1 = 0.4, logitpi_c1 = 0.2)
  out <- orient_factor(pars, plan, ind)
  expect_equal(unname(out[c("lambda_y1", "lambda_y2", "lambda_y3")]),
               c(0.8, 0.7, -0.1))
  expect_equal(unname(out["alpha_c2"]), -1.5)
  expect_equal(out[c("nu_y1", "theta_y1", "logitpi_c1")],
               pars[c("nu_y1", "theta_y1", "logitpi_c1")])
  # an already positive orientation is left untouched
  expect_identical(orient_factor(out, plan, ind), out)

  # class-specific loadings (fmm4): each class is reflected on its own
  plan4 <- preset_plan("fmm4")
  pars4 <- c(lambda_y1_c1 = 0.8, lambda_y2_c1 = 0.7, lambda_y3_c1 = 0.6,
             lambda_y1_c2 = -0.5, lambda_y2_c2 = -0.4, lambda_y3_c2 = -0.9)
  out4 <- orient_factor(pars4, plan4, ind)
  expect_equal(unname(out4), c(0.8, 0.7, 0.6, 0.5, 0.4, 0.9))

  # no factor, nothing to do
  lpa <- c(nu_y1_c1 = -2, theta_y1_c1 = 1)
  expect_identical(orient_factor(lpa, preset_plan("lpa"), ind), lpa)
})

test_that("a fit reports convergence, replication, and admissibility separately", {
  skip_if_no_openmx()
  fit <- fit_fmm_single(small_sim(200), paste0("y", 1:6), k = 2, model = "fma",
                        starts = fmm_starts(4, 3, seed = 1))
  expect_true(fit$status$converged)
  expect_type(fit$status$replicated, "logical")
  expect_type(fit$status$admissible, "logical")
  d <- fit$diagnostics
  expect_named(d, c("admissible", "at_bound", "gradient_max", "ll_gain",
                    "hessian_pd", "scores_pd", "condition_number", "se_missing",
                    "notes"))
  expect_true(is.finite(d$gradient_max) && d$gradient_max >= 0)
  expect_true(isTRUE(d$hessian_pd))
  expect_true(isTRUE(d$scores_pd))
  # at a converged solution a Newton step has nothing left to gain
  expect_lt(d$ll_gain, 1e-6)
  expect_equal(sum(fit$class_counts), 200L)
  # loadings are reported in the positive orientation
  lam <- fit$estimates$estimate[fit$estimates$matrix == "lambda"]
  expect_gt(sum(lam), 0)
  expect_output(print(fit), "replicated:")
  expect_output(print(summary(fit)), "information matrix positive definite")

  # two final-stage starts cannot establish threefold replication
  small <- fit_fmm_single(small_sim(200), paste0("y", 1:6), k = 2, model = "lpa",
                          starts = fmm_starts(4, 2, seed = 1))
  expect_false(small$status$replicated)
  expect_match(small$status$note, "replicated")
  # ... unless the required count is lowered explicitly
  low <- fit_fmm_single(small_sim(200), paste0("y", 1:6), k = 2, model = "lpa",
                        starts = fmm_starts(4, 2, seed = 1, min_reps = 2))
  expect_equal(low$status$replicated, low$best_ll_replications >= 2)
})

test_that("nested starts put the k-class search next to the (k - 1)-class solution", {
  skip_if_no_openmx()
  d <- small_sim(200)
  ind <- paste0("y", 1:6)
  for (m in c("lpa", "fma", "fmm1", "fmm2", "fmm4")) {
    f1 <- fit_fmm_single(d, ind, k = 2, model = m, starts = fmm_starts(3, 2, seed = 1))
    f2 <- fit_fmm_single(d, ind, k = 3, model = m, starts = fmm_starts(3, 2, seed = 1),
                         nest_from = f1)
    sl <- f2$starts_log
    # two ways of splitting each of the two classes
    expect_equal(sum(sl$stage == 1 & sl$anchor == "nested"), 4, info = m)
    expect_equal(sum(sl$stage == 1), 3 + 4, info = m)
    # the larger model fits at least as well as the model nested in it
    expect_gte(f2$loglik, f1$loglik - 1e-6)
  }
  expect_error(fit_fmm_single(d, ind, k = 4, model = "lpa", nest_from = f1,
                              starts = tiny_starts()), "nest_from")

  # the starts themselves: the smaller solution with one class split in two
  f1 <- fit_fmm_single(d, ind, k = 2, model = "fma", starts = fmm_starts(3, 2, seed = 1))
  plan <- preset_plan("fma")
  vi <- internal_names(6)
  X <- stats::setNames(d[ind], vi)
  tmpl <- OpenMx::omxGetParameters(build_mixture_model(X, vi, 3L, plan,
                                                       base_values(X, 3L, plan, 1L)))
  ns <- nested_starts(f1, tmpl, 3L, plan, vi)
  expect_length(ns, 4)
  expect_true(all(vapply(ns, function(v) identical(names(v), names(tmpl)), logical(1))))
  p0 <- par_from_vector(OpenMx::omxGetParameters(f1$mxmodel),
                        par_map(names(OpenMx::omxGetParameters(f1$mxmodel)), 2L, vi))
  p3 <- par_from_vector(ns[[1]], par_map(names(tmpl), 3L, vi))
  # class 1 was split: its weight is shared between classes 1 and 3, whose
  # means lie on either side of the original ones
  expect_equal(p3$pi, c(p0$pi[1] / 2, p0$pi[2], p0$pi[1] / 2), tolerance = 1e-10)
  expect_equal((p3$nu[1, ] + p3$nu[3, ]) / 2, p0$nu[1, ], tolerance = 1e-10)
  expect_equal(p3$nu[2, ], p0$nu[2, ], tolerance = 1e-10)
  expect_equal(p3$lambda[1, ], p0$lambda[1, ], tolerance = 1e-10)

  # fit_fmm passes the smaller model on by default, and can be told not to
  run <- fit_fmm(d, ind, classes = 1:2, model = "lpa", starts = tiny_starts(),
                 verbose = FALSE)
  expect_true(any(run$fits$k2$starts_log$anchor %in% "nested"))
  solo <- fit_fmm(d, ind, classes = 1:2, model = "lpa", starts = tiny_starts(),
                  verbose = FALSE, nested = FALSE)
  expect_false(any(solo$fits$k2$starts_log$anchor %in% "nested"))
})

test_that("convergence is checked against the analytic gradient", {
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  fit <- fit_fmm_single(small_sim(200), ind, k = 2, model = "fma",
                        starts = fmm_starts(6, 3, seed = 1))
  vi <- internal_names(6)
  X <- stats::setNames(fit$data, vi)
  plan <- preset_plan("fma")
  pars <- OpenMx::omxGetParameters(fit$mxmodel)
  lb <- OpenMx::omxGetParameters(fit$mxmodel, fetch = "lbound")
  # away from the solution the predicted gain is close to the loglikelihood
  # that is actually lost
  moved <- pars
  moved["theta_v1_c1"] <- moved["theta_v1_c1"] * 1.2
  ll <- function(v) {
    sum(row_loglik(par_from_vector(v, par_map(names(v), 2L, vi)), loglik_data(X), TRUE))
  }
  gain <- newton_gain(fit_vcov(moved, X, vi, plan, 2L), at_lower_bound(moved, lb))
  lost <- ll(pars) - ll(moved)
  expect_gt(lost, 0.05)
  expect_equal(gain, lost, tolerance = 0.5)
  # a parameter at its bound is left out of the check
  bound <- stats::setNames(rep(FALSE, length(pars)), names(pars))
  bound["theta_v1_c1"] <- TRUE
  expect_lt(newton_gain(fit_vcov(moved, X, vi, plan, 2L), bound), gain)
  expect_true(is.na(newton_gain(list(gradient = NULL, information = NULL,
                                     hessian_pd = NA), bound)))

  # an optimizer status of 0 is not enough: at a point that is not
  # stationary the fit is reported as not converged, with the reason
  m <- OpenMx::omxSetParameters(fit$mxmodel, labels = names(moved), values = unname(moved))
  m <- OpenMx::mxRun(m, useOptimizer = FALSE, silent = TRUE, suppressWarnings = TRUE)
  off <- build_fmmflow_fit(
    m, X, vi, 2L, plan, fit$starts_log, fit$best_ll_replications,
    list(code = 0, reason = "OK", ok = TRUE, note = NA_character_,
         replicated = TRUE, min_reps = 3L),
    "intercept", nrow(X), control = fit$control, user_names = ind)
  expect_true(off$status$ok)
  expect_false(off$status$converged)
  expect_match(off$status$note, "first-order conditions not met")
  expect_false(fit_table(off)$converged)
  expect_output(print(off), "converged:  NO")
})

test_that("a class with a single member is flagged through the scores", {
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  d <- small_sim(150)
  d[1, ind] <- d[1, ind] + 25
  fit <- fit_fmm_single(d, ind, k = 2, model = "lpa", residuals = "equal",
                        starts = fmm_starts(8, 3, seed = 1))
  expect_equal(min(fit$class_counts), 1L)
  # an interior solution with a positive-definite information matrix ...
  expect_true(fit$status$admissible)
  expect_true(fit$diagnostics$hessian_pd)
  # ... whose scores carry no information about the means of that class
  expect_false(fit$diagnostics$scores_pd)
  expect_match(fit$status$note, "outer-product matrix of the scores singular")
  lone <- fit$estimates$matrix == "nu" &
    fit$estimates$class == which.min(fit$class_counts)
  expect_true(all(is.na(fit$estimates$se_robust[lone])))
  expect_true(all(is.finite(fit$estimates$se[lone])))
  expect_true(all(is.finite(fit$estimates$se_robust[!lone])))
})

test_that("only random starts count toward replication", {
  skip_if_no_openmx()
  d <- small_sim(200)
  ind <- paste0("y", 1:6)
  f1 <- fit_fmm_single(d, ind, k = 2, model = "lpa", starts = fmm_starts(6, 3, seed = 1))
  f2 <- fit_fmm_single(d, ind, k = 3, model = "lpa", starts = fmm_starts(6, 3, seed = 1),
                       nest_from = f1)
  sl <- f2$starts_log[f2$starts_log$stage == 2L, ]
  # the final stage holds the three best random starts and, in addition,
  # every start placed next to the smaller model
  expect_equal(sum(sl$anchor == "nested"), 4)
  expect_equal(sum(sl$anchor != "nested"), 3)
  best <- min(f2$starts_log$minus2ll, na.rm = TRUE)
  expect_equal(f2$best_ll_replications,
               sum(sl$anchor != "nested" & abs(sl$minus2ll - best) <= 1e-3))
  expect_lte(f2$best_ll_replications, 3)

  # a supplied start can give the solution but is not a replication of it
  v <- OpenMx::omxGetParameters(f1$mxmodel)
  again <- fit_fmm_single(d, ind, k = 2, model = "lpa",
                          starts = fmm_starts(4, 3, seed = 2), init = list(v))
  sl <- again$starts_log[again$starts_log$stage == 2L, ]
  expect_equal(sum(sl$anchor == "supplied"), 1)
  expect_equal(sum(sl$anchor != "supplied"), 3)
  expect_lte(again$best_ll_replications, 3)
  expect_gte(again$loglik, f1$loglik - 1e-6)
  expect_output(print(again), "of 3 random final-stage starts")
})

test_that("the Hessian can be skipped without changing the solution", {
  skip_if_no_openmx()
  d <- small_sim(200)
  ind <- paste0("y", 1:6)
  full <- fit_fmm_single(d, ind, k = 2, model = "fma", starts = fmm_starts(6, 3, seed = 1))
  quick <- fit_fmm_single(d, ind, k = 2, model = "fma", starts = fmm_starts(6, 3, seed = 1),
                          hessian = FALSE)
  expect_equal(quick$loglik, full$loglik, tolerance = 1e-8)
  expect_equal(quick$estimates$estimate, full$estimates$estimate, tolerance = 1e-4)
  expect_equal(quick$posterior, full$posterior, tolerance = 1e-4)
  expect_true(all(is.na(quick$estimates$se)))
  expect_true(all(is.na(quick$estimates$se_robust)))
  expect_true(is.na(quick$diagnostics$hessian_pd))
  expect_true(quick$status$admissible)
  expect_false(grepl("information matrix", quick$status$note %||% ""))
  expect_true(all(!is.na(full$estimates$se)))
})
