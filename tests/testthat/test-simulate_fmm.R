test_that("simulate_fmm returns the documented structure", {
  d <- simulate_fmm(n = 100, seed = 1)
  expect_s3_class(d, "data.frame")
  expect_equal(dim(d), c(100, 8))
  expect_named(d, c("id", paste0("y", 1:6), "class"))
  d2 <- simulate_fmm(n = 50, seed = 1, return_class = FALSE)
  expect_named(d2, c("id", paste0("y", 1:6)))
})

test_that("simulate_fmm is reproducible under a seed", {
  a <- simulate_fmm(n = 200, seed = 42)
  b <- simulate_fmm(n = 200, seed = 42)
  expect_identical(a, b)
})

test_that("simulate_fmm respects population structure at large n", {
  d <- simulate_fmm(n = 20000, seed = 7)
  props <- as.numeric(table(d$class)) / nrow(d)
  expect_true(all(abs(props - c(0.35, 0.33, 0.32)) < 0.02))
  m1 <- colMeans(d[d$class == 1, paste0("y", 1:6)])
  expect_true(all(abs(m1 - c(5.5, 5.2, 4.0, 3.0, 2.2, 2.0)) < 0.1))
  v <- stats::var(d[d$class == 2, "y1"])
  expect_true(abs(v - (0.8^2 + 0.5^2)) < 0.1)
})

test_that("simulate_fmm validates arguments", {
  expect_error(simulate_fmm(props = c(0.5, 0.6)), "sum to 1")
  expect_error(simulate_fmm(loadings = c(1, 1)), "column per loading")
  expect_error(simulate_fmm(resid_sd = c(1, 1)), "same length")
  expect_error(simulate_fmm(intercepts = matrix(0, 2, 6)), "row per class")
  expect_error(simulate_fmm(factor_sd = -1), "positive")
})

test_that("packaged fmm_sim matches its generator", {
  expect_equal(nrow(fmm_sim), 700)
  set.seed(20260619)
  regen <- simulate_fmm()
  expect_identical(fmm_sim, regen)
})
