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

test_that("classification error and BCH weights have their defining properties", {
  skip_if_no_openmx()
  fit <- fit_fmm_single(small_sim(250), paste0("y", 1:6), k = 3, model = "lpa",
                        starts = tiny_starts())
  post <- posterior_probs(fit)
  for (how in c("modal", "proportional")) {
    ce <- classification_error(fit, assignment = how)
    expect_equal(unname(rowSums(ce$D)), rep(1, 3))
    expect_equal(unname(rowSums(ce$avg_posterior)), rep(1, 3))
    expect_equal(unname(ce$logits[, 3]), rep(0, 3))
    expect_equal(sum(ce$n_assigned), 250)
    # the assigned class sizes are the latent class sizes passed through D
    expect_equal(unname(colSums(post) %*% ce$D)[1, ], unname(ce$n_assigned))
    w <- bch_weights(fit, assignment = how)
    expect_equal(dim(w), c(250L, 3L))
    expect_equal(rowSums(w), rep(1, 250))
    # weighting undoes the classification error in the class sizes
    expect_equal(unname(colSums(w)), unname(colSums(post)))
  }
  expect_equal(unname(classification_error(fit)$n_assigned),
               as.numeric(table(factor(classify(fit), levels = 1:3))))

  # one class: nothing to correct
  one <- fit_fmm_single(small_sim(100), paste0("y", 1:6), k = 1, model = "lpa",
                        starts = tiny_starts())
  expect_equal(unname(bch_weights(one)[, 1]), rep(1, 100))
  expect_equal(unname(classification_error(one)$D[1, 1]), 1)
})

test_that("compare_classes lays out how the classes of two solutions correspond", {
  skip_if_no_openmx()
  d <- small_sim(250)
  ind <- paste0("y", 1:6)
  run <- fit_fmm(d, ind, classes = 2:3, model = "lpa", starts = tiny_starts(),
                 verbose = FALSE)
  cc <- compare_classes(run$fits$k2, run$fits$k3)
  expect_s3_class(cc, "fmm_class_comparison")
  expect_equal(dim(cc$distance), c(2L, 3L))
  expect_true(all(cc$distance >= 0))
  expect_equal(sum(cc$crosstab), 250)
  expect_equal(unname(rowSums(cc$crosstab)),
               as.numeric(table(factor(classify(run$fits$k2), levels = 1:2))))
  expect_length(cc$nearest$a_to_b, 2)
  expect_length(cc$nearest$b_to_a, 3)
  expect_output(print(cc), "Profile distance between classes")

  # a model compared with itself: every class is its own nearest class
  same <- compare_classes(run$fits$k3, run$fits$k3)
  expect_equal(unname(diag(same$distance)), rep(0, 3))
  expect_equal(unname(same$nearest$a_to_b), 1:3)
  expect_equal(unname(diag(same$crosstab)), unname(rowSums(same$crosstab)))

  # different data: profiles are compared, assignments are not
  other <- fit_fmm_single(small_sim(120), ind, k = 2, model = "lpa",
                          starts = tiny_starts())
  expect_null(compare_classes(run$fits$k2, other)$crosstab)
  two <- fit_fmm_single(d, ind[1:4], k = 2, model = "lpa", starts = tiny_starts())
  expect_error(compare_classes(run$fits$k2, two), "same indicators")
})
