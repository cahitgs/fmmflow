test_that("shape_level separates classes that cross from classes that are ordered", {
  skip_on_cran()
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  st <- fmm_starts(20, 5, seed = 1)

  # crossing profiles (the tutorial population): almost no level component
  crossing <- fit_fmm_single(fmm_sim, ind, k = 3, model = "fma", starts = st)
  s <- shape_level(crossing)
  expect_s3_class(s, "fmm_shape_level")
  expect_equal(s$direction_type, "factor")
  expect_lt(s$share_level, 0.05)
  expect_equal(s$share_level + s$share_shape, 1)
  expect_equal(sum(s$direction^2), 1)
  expect_equal(dim(s$shape), c(3L, 6L))
  # the decomposition is exact: profile = level * direction + shape, and
  # the shape part has nothing left along the direction
  expect_equal(unname(s$profiles),
               unname(tcrossprod(s$level, s$direction) + s$shape), tolerance = 1e-12)
  expect_equal(unname(drop(s$shape %*% s$direction)), rep(0, 3), tolerance = 1e-12)
  # centered at the mixture mean
  expect_equal(unname(colSums(s$profiles * crossing$weights)), rep(0, 6),
               tolerance = 1e-10)
  expect_output(print(s), "level:")

  # three groups ordered along one factor: almost nothing but level
  lam <- c(0.80, 0.85, 0.70, 0.75, 0.80, 0.70)
  ordered <- simulate_fmm(n = 900, props = c(0.3, 0.4, 0.3),
                          intercepts = rbind(3.5 - 1.6 * lam, rep(3.5, 6),
                                             3.5 + 1.6 * lam), seed = 31)
  fma <- fit_fmm_single(ordered, ind, k = 3, model = "fma", starts = st)
  expect_gt(shape_level(fma)$share_level, 0.9)
  lpa <- fit_fmm_single(ordered, ind, k = 3, model = "lpa", starts = st)
  sl <- shape_level(lpa)
  expect_equal(sl$direction_type, "elevation")       # no factor, no loadings
  expect_gt(sl$share_level, 0.9)
  expect_true(!is.unsorted(sl$level))                # classes are level-ordered
  expect_error(shape_level(lpa, direction = "factor"), "class-invariant loadings")

  one <- fit_fmm_single(small_sim(100), ind, k = 1, model = "lpa", starts = tiny_starts())
  expect_error(shape_level(one), "at least two classes")
})
