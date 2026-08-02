test_that("ldmvnorm matches independent-normal products", {
  x <- matrix(rnorm(30), 10, 3)
  mu <- c(0.5, -0.2, 1)
  s <- c(1.2, 0.7, 2)
  ld <- fmmflow:::ldmvnorm(x, mu, diag(s^2))
  ld_ref <- rowSums(vapply(1:3, function(j) {
    stats::dnorm(x[, j], mu[j], s[j], log = TRUE)
  }, numeric(10)))
  expect_equal(ld, ld_ref, tolerance = 1e-10)
})

test_that("ldmvnorm matches a hand-computed correlated bivariate case", {
  Sigma <- matrix(c(1, 0.6, 0.6, 2), 2, 2)
  mu <- c(1, -1)
  x <- matrix(c(0.3, 0.2), 1, 2)
  dev <- as.numeric(x - mu)
  q <- as.numeric(t(dev) %*% solve(Sigma) %*% dev)
  ld_ref <- -0.5 * (2 * log(2 * pi) + log(det(Sigma)) + q)
  expect_equal(as.numeric(fmmflow:::ldmvnorm(x, mu, Sigma)), ld_ref,
               tolerance = 1e-10)
})

test_that("posterior_matrix handles missing patterns and all-missing rows", {
  mu <- list(c(0, 0), c(3, 3))
  sg <- list(diag(2), diag(2))
  X <- rbind(c(0, 0), c(3, 3), c(0, NA), c(NA, NA))
  pm <- fmmflow:::posterior_matrix(mu, sg, c(0.5, 0.5), X)
  expect_equal(dim(pm$posterior), c(4, 2))
  expect_true(all(abs(rowSums(pm$posterior) - 1) < 1e-12))
  expect_gt(pm$posterior[1, 1], 0.9)
  expect_gt(pm$posterior[2, 2], 0.9)
  # all-missing row: posterior equals the priors
  expect_equal(pm$posterior[4, ], c(0.5, 0.5), tolerance = 1e-12)
})

test_that("row loglikelihoods reconstruct the optimizer -2LL (FIML)", {
  skip_if_no_openmx()
  d <- small_sim(200)
  d$y2[1:10] <- NA
  fit <- fit_fmm_single(d, paste0("y", 1:6), k = 2, model = "lpa",
                        starts = tiny_starts())
  pm <- fmmflow:::posterior_matrix(fit$mu, fit$sigma, fit$weights,
                                   fit$data)
  m2ll <- -2 * sum(pm$loglik_rows)
  expect_equal(m2ll, -2 * fit$loglik, tolerance = 1e-6 * abs(2 * fit$loglik))
})
