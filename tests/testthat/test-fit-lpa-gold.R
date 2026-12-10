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
  expect_equal(fit$scaling, ref$scaling, tolerance = 1e-4)

  # Classification error against the tables Mplus prints for this model.
  # Mplus numbers its classes differently; match them through the class
  # counts under modal assignment (341, 144, 215).
  ce <- classification_error(fit)
  p <- match(c(341, 144, 215), fit$class_counts)
  expect_false(anyNA(p))
  mplus_D <- rbind(c(0.969, 0.003, 0.029),
                   c(0.004, 0.964, 0.031),
                   c(0.038, 0.027, 0.935))
  mplus_avg <- rbind(c(0.974, 0.002, 0.024),
                     c(0.006, 0.954, 0.040),
                     c(0.046, 0.021, 0.934))
  mplus_logits <- rbind(c(3.524, -2.426, 0),
                        c(-1.991, 3.429, 0),
                        c(-3.203, -3.558, 0))
  D <- unname(ce$D[p, p])
  expect_true(all(abs(D - mplus_D) < 6e-4))
  expect_true(all(abs(unname(ce$avg_posterior[p, p]) - mplus_avg) < 6e-4))
  expect_true(all(abs(log(D / D[, 3]) - mplus_logits) < 2e-3))
})
