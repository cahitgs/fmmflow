# Gold-standard test: the k = 3 factor mixture (Morin FMA spec) on the
# shipped fmm_demo.dat must reproduce the Mplus solution.
test_that("FMA k = 3 reproduces the Mplus gold standard", {
  skip_on_cran()
  skip_if_no_openmx()
  dat <- read_fmm_demo()
  ind <- paste0("y", 1:6)
  ref <- mplus_ref$fma_k3

  fit <- fit_fmm_single(dat, ind, k = 3, model = "fma",
                        starts = fmm_starts(8, 2, seed = 1))

  expect_true(fit$status$ok)
  expect_equal(fit$npar, ref$npar)
  expect_equal(fit$loglik, ref$ll, tolerance = 0.5 / abs(ref$ll))
  expect_equal(unname(fit$indices["entropy"]), ref$entropy, tolerance = 0.01)

  lam <- fit$estimates[fit$estimates$matrix == "lambda", ]
  lam <- lam$estimate[match(ind, lam$indicator)]
  expect_true(all(abs(lam - ref$loadings) < 0.02))

  expect_true(all(abs(sort(fit$weights) - ref$props_sorted) < 0.01))

  # class-specific intercepts, classes sorted ascending by nu_y1 (the fit's
  # default reporting order); rows of the reference are sorted the same way
  nu <- fit$estimates[fit$estimates$matrix == "nu", ]
  nu_mat <- t(vapply(seq_len(3), function(cc) {
    v <- nu[nu$class == cc, ]
    v$estimate[match(ind, v$indicator)]
  }, numeric(6)))
  expect_true(all(abs(nu_mat - ref$intercepts_sorted) < 0.05))

  # robust (sandwich) standard errors reproduce Mplus MLR: compare the
  # Est./S.E. ratios of the loadings, which Mplus prints to three decimals,
  # and the scaling correction factor of the loglikelihood
  lam_all <- fit$estimates[fit$estimates$matrix == "lambda", ]
  lam_all <- lam_all[match(ind, lam_all$indicator), ]
  z_robust <- lam_all$estimate / lam_all$se_robust
  expect_true(all(abs(z_robust - ref$loadings_z_mlr) < 0.002))
  expect_equal(fit$scaling, ref$scaling, tolerance = 1e-4)
  # the maximum-likelihood standard errors are a different quantity ...
  expect_true(any(abs(lam_all$estimate / lam_all$se - ref$loadings_z_mlr) > 0.1))
  # ... and are the ones OpenMx itself reports
  expect_equal(unname(sqrt(diag(vcov(fit)))), unname(fit$estimates$se[
    match(rownames(vcov(fit)), fit$estimates$label)]), tolerance = 1e-8)
  expect_equal(unname(sqrt(diag(vcov(fit, type = "robust")))),
               unname(fit$estimates$se_robust[
                 match(rownames(vcov(fit)), fit$estimates$label)]),
               tolerance = 1e-10)

  # classification recovers the generating classes almost perfectly
  agree <- table(dat$trueclass, fit$assignment)
  expect_gt(sum(apply(agree, 1, max)) / nrow(dat), 0.98)
})
