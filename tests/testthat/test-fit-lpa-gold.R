# Gold-standard test: k = 3 LPA with class-varying variances on the shipped
# fmm_demo.dat. This likelihood surface has a strong competing local optimum
# at LL = -6329.178; reaching the Mplus global optimum (-6325.374, which Mplus
# located with STARTS = 120 30) requires the full multistart rotation. The
# seed below is verified to reach it with 24/6 starts.
test_that("LPA k = 3 reproduces the Mplus gold standard", {
  skip_on_cran()
  skip_if_no_openmx()
  dat <- read_fmm_demo()
  ind <- paste0("y", 1:6)
  ref <- mplus_ref$lpa_k3

  fit <- fit_fmm_single(dat, ind, k = 3, model = "lpa",
                        starts = fmm_starts(24, 6, seed = 2))

  expect_true(fit$status$ok)
  expect_equal(fit$npar, ref$npar)
  expect_equal(fit$loglik, ref$ll, tolerance = 0.5 / abs(ref$ll))
  ic <- fit$indices
  expect_equal(unname(ic["AIC"]), ref$aic, tolerance = 1.5)
  expect_equal(unname(ic["BIC"]), ref$bic, tolerance = 1.5)
  expect_equal(unname(ic["aBIC"]), ref$abic, tolerance = 1.5)
})
