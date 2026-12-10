# The plain-R loglikelihood (R/loglik.R) shares nothing with the OpenMx
# model except the parameter labels, so agreement between the two is a
# check on both.
loglik_at_fit <- function(fit) {
  ind <- internal_names(length(fit$indicators))
  v <- OpenMx::omxGetParameters(fit$mxmodel)
  map <- par_map(names(v), fit$k, ind)
  d <- loglik_data(stats::setNames(fit$data, ind))
  plan <- preset_plan(fit$model, fit$residuals)
  list(ll = sum(row_loglik(par_from_vector(v, map), d, plan$factor)),
       scores = casewise_scores(v, map, d, plan$factor))
}

test_that("the plain-R loglikelihood equals the OpenMx one for every preset", {
  skip_on_cran()
  skip_if_no_openmx()
  d <- small_sim(220)
  ind <- paste0("y", 1:6)
  dm <- d
  set.seed(3)
  for (j in ind) dm[sample(nrow(dm), 20), j] <- NA
  specs <- list(c("lpa", "varying"), c("lpa", "equal"), c("fmm1", "equal"),
                c("fmm2", "equal"), c("fmm3", "equal"), c("fmm4", "varying"),
                c("fmm4", "equal"), c("fma", "varying"))
  for (sp in specs) for (dat in list(d, dm)) {
    fit <- fit_fmm_single(dat, ind, k = 2, model = sp[1], residuals = sp[2],
                          starts = fmm_starts(3, 2, seed = 1))
    chk <- loglik_at_fit(fit)
    expect_equal(chk$ll, fit$loglik, tolerance = 1e-9,
                 info = paste(sp, collapse = "/"))
    # at a maximum the scores sum to zero over the sample, except for a
    # parameter held at a bound
    free <- !(fit$estimates$label[match(colnames(chk$scores), names(
      OpenMx::omxGetParameters(fit$mxmodel)))] %in% fit$diagnostics$at_bound)
    if (fit$status$converged && fit$status$admissible) {
      expect_lt(max(abs(colSums(chk$scores))), 0.05)
    }
    expect_equal(nrow(chk$scores), nrow(fit$data))
    expect_true(all(c("se", "se_robust") %in% names(fit$estimates)))
  }
})

test_that("robust and maximum-likelihood standard errors agree under normality in large samples", {
  skip_on_cran()
  skip_if_no_openmx()
  big <- simulate_fmm(n = 4000, seed = 11)
  fit <- fit_fmm_single(big, paste0("y", 1:6), k = 3, model = "fma",
                        starts = fmm_starts(4, 2, seed = 1))
  ratio <- fit$estimates$se_robust / fit$estimates$se
  expect_true(all(abs(ratio - 1) < 0.15))
  expect_equal(fit$scaling, 1, tolerance = 0.05)
  expect_error(vcov(structure(list(), class = "fmmflow_fit")), "refit")
})

test_that("robust standard errors respond to non-normal within-class data", {
  skip_on_cran()
  skip_if_no_openmx()
  heavy <- function(n) stats::rt(n, 5) / sqrt(5 / 3)   # variance 1, heavy tails
  d <- simulate_fmm(n = 3000, rdist = heavy, seed = 12)
  fit <- fit_fmm_single(d, paste0("y", 1:6), k = 3, model = "fma",
                        starts = fmm_starts(4, 2, seed = 1))
  th <- fit$estimates[fit$estimates$matrix == "theta", ]
  # heavy tails inflate the sampling variance of variance estimates, which
  # only the sandwich estimator picks up
  expect_gt(mean(th$se_robust / th$se), 1.15)
  expect_gt(fit$scaling, 1.05)
})
