test_that("ic_from_ll reproduces the Mplus-verifiable values", {
  ic <- ic_from_ll(mplus_ref$fma_k3$ll, mplus_ref$fma_k3$npar, 700)
  expect_equal(unname(ic["AIC"]), mplus_ref$fma_k3$aic, tolerance = 1e-3)
  expect_equal(unname(ic["BIC"]), mplus_ref$fma_k3$bic, tolerance = 1e-3)
  expect_equal(unname(ic["aBIC"]), mplus_ref$fma_k3$abic, tolerance = 1e-3)
  ic2 <- ic_from_ll(mplus_ref$lpa_k3$ll, mplus_ref$lpa_k3$npar, 700)
  expect_equal(unname(ic2["AIC"]), mplus_ref$lpa_k3$aic, tolerance = 1e-3)
  expect_equal(unname(ic2["BIC"]), mplus_ref$lpa_k3$bic, tolerance = 1e-3)
  expect_equal(unname(ic2["aBIC"]), mplus_ref$lpa_k3$abic, tolerance = 1e-3)
})

test_that("CAIC and AWE follow their formulas", {
  ic <- ic_from_ll(-100, 5, 200)
  expect_equal(unname(ic["CAIC"]), 200 + 5 * (log(200) + 1))
  expect_equal(unname(ic["AWE"]), 200 + 2 * 5 * (log(200) + 1.5))
})

test_that("entropy statistics behave", {
  post_certain <- matrix(c(1, 0, 0, 1, 1, 0), ncol = 2, byrow = TRUE)
  es <- fmmflow:::entropy_stats(post_certain)
  expect_equal(es$entropy, 1, tolerance = 1e-6)
  post_uniform <- matrix(0.5, nrow = 4, ncol = 2)
  es2 <- fmmflow:::entropy_stats(post_uniform)
  expect_equal(es2$entropy, 0, tolerance = 1e-6)
  expect_equal(es2$entropy_raw, 4 * log(2), tolerance = 1e-6)
  es1 <- fmmflow:::entropy_stats(matrix(1, nrow = 3, ncol = 1))
  expect_true(is.na(es1$entropy))
})

test_that("avg_posteriors averages within assigned class", {
  post <- rbind(c(0.9, 0.1), c(0.8, 0.2), c(0.3, 0.7))
  app <- fmmflow:::avg_posteriors(post, c(1, 1, 2))
  expect_equal(app, c(0.85, 0.7))
  app2 <- fmmflow:::avg_posteriors(post, c(1, 1, 1))
  expect_true(is.na(app2[2]))
})
