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
