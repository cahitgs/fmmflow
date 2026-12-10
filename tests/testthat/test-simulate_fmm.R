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

test_that("simulate_fmm reaches the populations of the other presets", {
  # classes that differ only in the factor mean and variance (fmm1/fmm2)
  d <- simulate_fmm(n = 20000, props = c(0.6, 0.4), intercepts = rep(3, 6),
                    factor_mean = c(0, 1.5), factor_sd = c(1, 0.7), seed = 3)
  m <- tapply(d$y1, d$class, mean)
  expect_true(all(abs(m - c(3, 3 + 0.8 * 1.5)) < 0.05))
  s <- tapply(d$y1, d$class, stats::sd)
  expect_true(all(abs(s - sqrt(c(0.64 + 0.25, 0.64 * 0.49 + 0.25))) < 0.05))

  # class-specific loadings and residual standard deviations (fmm4)
  lam <- rbind(rep(0.8, 6), rep(0.3, 6))
  rsd <- rbind(rep(0.5, 6), rep(0.9, 6))
  d4 <- simulate_fmm(n = 20000, props = c(0.5, 0.5), loadings = lam,
                     intercepts = rbind(rep(2, 6), rep(4, 6)), resid_sd = rsd,
                     seed = 4)
  v <- tapply(d4$y1, d4$class, stats::var)
  expect_true(all(abs(v - c(0.8^2 + 0.5^2, 0.3^2 + 0.9^2)) < 0.05))

  pop <- attr(d4, "population")
  expect_equal(pop$loadings, lam)
  expect_equal(pop$resid_sd, rsd)
  expect_equal(dim(attr(simulate_fmm(n = 10, seed = 1), "population")$loadings),
               c(3L, 6L))
})

test_that("simulate_fmm deletes values completely at random on request", {
  d <- simulate_fmm(n = 5000, missing = 0.10, seed = 4)
  y <- d[paste0("y", 1:6)]
  expect_true(all(abs(colMeans(is.na(y)) - 0.10) < 0.02))
  expect_true(all(rowSums(!is.na(y)) > 0))
  # per-indicator rates, and no extra random draws when nothing is deleted
  d2 <- simulate_fmm(n = 5000, missing = c(0, 0, 0, 0, 0, 0.3), seed = 4)
  expect_equal(sum(is.na(d2[paste0("y", 1:5)])), 0)
  expect_true(abs(mean(is.na(d2$y6)) - 0.3) < 0.03)
  expect_error(simulate_fmm(missing = 1.2), "proportion")
  expect_error(simulate_fmm(factor_mean = c(0, 1)), "per class")
})

test_that("simulate_fmm accepts a non-normal generating distribution", {
  skewed <- function(n) (stats::rchisq(n, 4) - 4) / sqrt(8)
  d <- simulate_fmm(n = 20000, rdist = skewed, seed = 5)
  r <- d$y1[d$class == 2]
  skew <- mean((r - mean(r))^3) / stats::sd(r)^3
  expect_gt(skew, 0.5)
  # the first two moments are those of the normal case
  expect_true(abs(stats::var(r) - (0.8^2 + 0.5^2)) < 0.05)
})
