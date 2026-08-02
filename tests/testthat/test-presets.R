test_that("preset registry is consistent", {
  reg <- fmm_presets()
  expect_setequal(reg$preset, c("lpa", "fmm1", "fmm2", "fmm3", "fmm4", "fma"))
})

test_that("npar_expected reproduces the audited counts (J = 6, K = 3)", {
  np <- function(m, r = "varying") fmmflow:::npar_expected(m, r, 6L, 3L)
  expect_equal(np("lpa"), 38)            # matches Mplus fmm_demo_LPA.out
  expect_equal(np("lpa", "equal"), 26)
  expect_equal(np("fmm1"), 22)
  expect_equal(np("fmm2"), 24)
  expect_equal(np("fmm3"), 32)
  expect_equal(np("fmm4"), 56)
  expect_equal(np("fma"), 44)            # matches Mplus fmm_demo_FMM.out
  expect_equal(np("fma", "equal"), np("fmm3"))
})

test_that("built models have exactly the expected free parameters", {
  skip_if_no_openmx()
  X <- small_sim(80)[paste0("y", 1:6)]
  for (m in c("lpa", "fmm1", "fmm2", "fmm3", "fmm4", "fma")) {
    for (k in c(1L, 2L, 3L)) {
      plan <- fmmflow:::preset_plan(m, "varying")
      vals <- fmmflow:::base_values(X, k, plan, seed = 1)
      mod <- fmmflow:::build_mixture_model(X, paste0("y", 1:6), k, plan, vals)
      expect_equal(
        length(OpenMx::omxGetParameters(mod)),
        fmmflow:::npar_expected(m, "varying", 6L, k),
        info = paste(m, "k =", k)
      )
    }
  }
})

test_that("shared labels impose invariance; class suffixes free it", {
  skip_if_no_openmx()
  X <- small_sim(80)[paste0("y", 1:6)]
  plan <- fmmflow:::preset_plan("fma", "varying")
  vals <- fmmflow:::base_values(X, 2L, plan, seed = 1)
  mod <- fmmflow:::build_mixture_model(X, paste0("y", 1:6), 2L, plan, vals)
  # invariant loadings: identical labels in both classes
  expect_identical(mod$class1$Lambda$labels, mod$class2$Lambda$labels)
  # class-varying intercepts and residuals: distinct labels
  expect_false(any(mod$class1$Nu$labels %in% mod$class2$Nu$labels))
  expect_true(all(grepl("_c1$", mod$class1$Nu$labels)))
  expect_true(all(grepl("_c2$", diag(mod$class2$Theta$labels))))
  # factor identification: psi fixed at 1, alpha fixed at 0
  expect_false(any(mod$class1$Psi$free))
  expect_equal(unname(mod$class1$Psi$values[1, 1]), 1)
  expect_false(any(mod$class1$Alpha$free))
  expect_equal(unname(mod$class1$Alpha$values[1, 1]), 0)
  # weights: last logit fixed at 0
  expect_identical(as.logical(mod$weights$free), c(TRUE, FALSE))
})

test_that("fmm1/fmm2 free factor means in classes >= 2 only", {
  skip_if_no_openmx()
  X <- small_sim(80)[paste0("y", 1:6)]
  for (m in c("fmm1", "fmm2")) {
    plan <- fmmflow:::preset_plan(m, "varying")
    vals <- fmmflow:::base_values(X, 2L, plan, seed = 1)
    mod <- fmmflow:::build_mixture_model(X, paste0("y", 1:6), 2L, plan, vals)
    expect_false(any(mod$class1$Alpha$free))
    expect_true(all(mod$class2$Alpha$free))
    expect_identical(mod$class1$Nu$labels, mod$class2$Nu$labels)
  }
  plan2 <- fmmflow:::preset_plan("fmm2", "varying")
  vals2 <- fmmflow:::base_values(X, 2L, plan2, seed = 1)
  mod2 <- fmmflow:::build_mixture_model(X, paste0("y", 1:6), 2L, plan2, vals2)
  expect_false(any(mod2$class1$Psi$free))
  expect_true(all(mod2$class2$Psi$free))
})

test_that("label parser round-trips constructor output", {
  labs <- c("lambda_y1", "nu_y2_c3", "theta_y10_c12", "psi_c2", "alpha",
            "logitpi_c1")
  info <- fmmflow:::parse_labels(labs, c("y1", "y2", "y10"))
  expect_equal(info$matrix,
               c("lambda", "nu", "theta", "psi", "alpha", "logitpi"))
  expect_equal(info$indicator, c("y1", "y2", "y10", NA, NA, NA))
  expect_equal(info$class, c(NA, 3L, 12L, 2L, NA, 1L))
})
