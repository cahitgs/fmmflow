test_that("blrt returns a valid result table", {
  skip_on_cran()
  skip_if_no_openmx()
  run <- fit_fmm(small_sim(200), paste0("y", 1:6), classes = 1:2,
                 model = "lpa", starts = tiny_starts(), verbose = FALSE)
  res <- suppressWarnings(blrt(run, k = 2, n_boot = 3, seed = 1,
                               verbose = FALSE,
                               starts = fmm_starts(2, 1, seed = 1)))
  expect_s3_class(res, "fmm_blrt")
  expect_equal(res$k, 2)
  expect_true(res$T > 0)
  expect_true(res$p > 0 && res$p <= 1)
  expect_true(res$n_boot_used + res$n_failed == 3)
  expect_output(print(res), "Bootstrapped likelihood ratio test")
  expect_error(blrt(run, k = 5), "must be present")
})
