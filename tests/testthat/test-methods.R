make_run <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      cache <<- fit_fmm(small_sim(250), paste0("y", 1:6), classes = 1:2,
                        model = "lpa", starts = tiny_starts(),
                        verbose = FALSE)
    }
    cache
  }
})

test_that("fit_fmm returns a coherent run object", {
  skip_if_no_openmx()
  run <- make_run()
  expect_s3_class(run, "fmmflow_run")
  expect_named(run$fits, c("k1", "k2"))
  expect_s3_class(run$fits$k2, "fmmflow_fit")
  expect_equal(run$n, 250)
  expect_output(print(run), "fmmflow enumeration")
  s <- summary(run)
  expect_output(print(s), "Preferred k by criterion")
})

test_that("fit_table honors its column contract", {
  skip_if_no_openmx()
  run <- make_run()
  tab <- fit_table(run)
  expect_named(tab, c("model", "k", "npar", "LL", "converged", "replicated",
                      "admissible", "best_ll_reps",
                      "AIC", "BIC", "aBIC", "CAIC", "AWE", "entropy",
                      "smallest_class_pct", "smallest_class_n", "min_avg_pp",
                      "warnings"))
  expect_equal(tab$k, c(1, 2))
  expect_true(all(tab$converged))
  # the smallest class is reported as a count as well as a percentage
  expect_equal(tab$smallest_class_n[tab$k == 1], 250L)
  expect_equal(tab$smallest_class_n[tab$k == 2],
               min(table(classify(run$fits$k2))))
  expect_equal(tab$smallest_class_pct, 100 * tab$smallest_class_n / 250)
  # list method rbinds runs
  tab2 <- fit_table(list(run, run))
  expect_equal(nrow(tab2), 4)
  # csv export
  f <- tempfile(fileext = ".csv")
  out <- fit_table(run, file = f)
  expect_true(file.exists(f))
  expect_equal(nrow(utils::read.csv(f)), 2)
})

test_that("single-fit methods work", {
  skip_if_no_openmx()
  run <- make_run()
  fit <- run$fits$k2
  expect_output(print(fit), "fmmflow fit: lpa, k = 2")
  expect_output(print(summary(fit)), "Parameter estimates")
  cf <- coef(fit)
  expect_true(is.numeric(cf) && !is.null(names(cf)))
  expect_equal(nrow(coef(fit, type = "tidy")), fit$npar)
  # coef() and vcov() are in the same order, so that z statistics can be
  # formed position by position
  for (type in c("ml", "robust")) {
    V <- vcov(fit, type = type)
    expect_identical(rownames(V), names(cf))
    expect_identical(colnames(V), names(cf))
    se <- if (type == "ml") fit$estimates$se else fit$estimates$se_robust
    expect_equal(unname(cf / sqrt(diag(V))), fit$estimates$estimate / se,
                 tolerance = 1e-10)
  }
  ll <- logLik(fit)
  expect_s3_class(ll, "logLik")
  expect_equal(as.numeric(stats::BIC(ll)), unname(fit$indices["BIC"]),
               tolerance = 1e-8)
  expect_equal(as.numeric(stats::AIC(ll)), unname(fit$indices["AIC"]),
               tolerance = 1e-8)
})

test_that("posteriors, classify, and augment are consistent", {
  skip_if_no_openmx()
  run <- make_run()
  fit <- run$fits$k2
  post <- posterior_probs(fit)
  expect_equal(dim(post), c(250, 2))
  expect_true(all(abs(rowSums(post) - 1) < 1e-8))
  cl <- classify(fit)
  expect_true(all(cl %in% 1:2))
  aug <- fmm_augment(fit)
  expect_named(aug, c(paste0("y", 1:6), ".class", ".prob_max",
                      ".prob1", ".prob2"))
  expect_equal(as.integer(aug$.class), cl)
  expect_error(fmm_augment(fit, data = fmm_sim), "rows")
})

test_that("plots return ggplot objects", {
  skip_if_no_openmx()
  run <- make_run()
  expect_s3_class(plot_ic(run), "ggplot")
  expect_s3_class(plot_entropy(run), "ggplot")
  expect_s3_class(plot_profiles(run$fits$k2), "ggplot")
  expect_s3_class(plot_profiles(run$fits$k2, standardized = TRUE), "ggplot")
  expect_s3_class(plot(run, type = "ic"), "ggplot")
  expect_s3_class(suppressMessages(plot(run, type = "profiles")), "ggplot")
  expect_s3_class(plot(run$fits$k2), "ggplot")
})

test_that("classes are reported in stable sorted order", {
  skip_if_no_openmx()
  run <- make_run()
  fit <- run$fits$k2
  first_means <- vapply(fit$mu, `[`, numeric(1), 1L)
  expect_true(!is.unsorted(first_means))
})
