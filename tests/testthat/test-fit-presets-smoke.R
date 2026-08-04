test_that("every factor preset estimates end-to-end at k = 2", {
  skip_on_cran()
  st <- fmm_starts(n_initial = 2, n_final = 1, seed = 1)
  expected_npar <- c(fmm1 = 20L, fmm2 = 21L, fmm3 = 25L, fmm4 = 37L)
  for (m in names(expected_npar)) {
    fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 2, model = m,
                          starts = st)
    expect_s3_class(fit, "fmmflow_fit")
    expect_equal(fit$npar, expected_npar[[m]])
    expect_true(is.finite(logLik(fit)))
    expect_equal(sum(fit$weights), 1, tolerance = 1e-6)
    expect_equal(length(fit$weights), 2L)
  }
})
