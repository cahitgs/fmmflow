# The EM search (R/em.R) is checked against the optimizer: a maximum found
# by OpenMx must be a fixed point of EM, EM must never lower the
# loglikelihood, and both searches must end at the same loglikelihood.
em_specs <- list(c("lpa", "varying"), c("lpa", "equal"), c("fmm1", "equal"),
                 c("fmm2", "equal"), c("fmm3", "equal"), c("fmm4", "varying"),
                 c("fmm4", "equal"), c("fma", "varying"))

test_that("an optimizer solution is a fixed point of EM, and EM is monotone", {
  skip_on_cran()
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  vi <- internal_names(6)
  d_full <- small_sim(220)
  d_miss <- d_full
  set.seed(5)
  for (j in ind) d_miss[sample(nrow(d_miss), 20), j] <- NA
  for (sp in em_specs) for (dat in list(d_full, d_miss)) {
    info <- paste(sp, collapse = "/")
    plan <- preset_plan(sp[1], sp[2])
    fit <- fit_fmm_single(dat, ind, k = 2, model = sp[1], residuals = sp[2],
                          starts = fmm_starts(3, 2, seed = 1, stage1 = "optimizer"))
    X <- stats::setNames(fit$data, vi)
    d <- loglik_data(X)
    v <- OpenMx::omxGetParameters(fit$mxmodel)
    map <- par_map(names(v), 2L, vi)
    par <- par_from_vector(v, map)
    es <- em_estep(par, d, plan$factor)
    expect_equal(es$ll, fit$loglik, tolerance = 1e-9, info = info)
    if (fit$status$admissible) {
      moved <- vector_from_par(em_mstep(par, es, d, plan), map, v) - v
      expect_lt(max(abs(moved)), 1e-3, label = paste("EM step from the optimum,", info))
    }
    # from the k-means starting values: the loglikelihood never goes down
    start <- OpenMx::omxGetParameters(
      build_mixture_model(X, vi, 2L, plan, base_values(X, 2L, plan, 1L)))
    par <- par_from_vector(start, par_map(names(start), 2L, vi))
    ll <- numeric(40)
    for (i in seq_along(ll)) {
      es <- em_estep(par, d, plan$factor)
      ll[i] <- es$ll
      par <- em_mstep(par, es, d, plan)
    }
    expect_true(all(diff(ll) > -1e-7), info = info)
    # the round trip between the vector and the matrix form is exact
    expect_equal(vector_from_par(par_from_vector(v, map), map, v), v, info = info)
  }
})

test_that("the EM search and the optimizer search end at the same loglikelihood", {
  skip_on_cran()
  skip_if_no_openmx()
  d <- small_sim(250)
  ind <- paste0("y", 1:6)
  for (sp in list(c("fma", 2L), c("lpa", 3L), c("fmm4", 2L))) {
    k <- as.integer(sp[2])
    em <- fit_fmm_single(d, ind, k = k, model = sp[1],
                         starts = fmm_starts(20, 5, seed = 1, stage1 = "em"))
    op <- fit_fmm_single(d, ind, k = k, model = sp[1],
                         starts = fmm_starts(8, 3, seed = 1, stage1 = "optimizer"))
    expect_equal(em$control$engine, "em")
    expect_equal(op$control$engine, "optimizer")
    expect_equal(em$loglik, op$loglik, tolerance = 1e-7, info = sp[1])
    expect_equal(em$estimates$estimate, op$estimates$estimate, tolerance = 1e-3,
                 info = sp[1])
    # EM runs are logged with their iteration counts, optimizer runs are not
    expect_true(all(!is.na(em$starts_log$iterations[em$starts_log$stage == 1])))
    expect_true(all(em$starts_log$iterations[em$starts_log$stage == 1] <= 50))
    expect_true(all(is.na(op$starts_log$iterations)))
    expect_true(em$status$converged)
  }
})

test_that("the default search is EM, and slow EM runs are finished by the optimizer", {
  expect_equal(search_engine("auto", preset_plan("fma")), "em")
  expect_equal(search_engine("auto", preset_plan("lpa")), "em")
  expect_equal(search_engine("auto", preset_plan("fmm3")), "em")
  expect_equal(search_engine("auto", preset_plan("fmm4")), "em")
  expect_equal(search_engine("auto", preset_plan("fmm1")), "em")
  expect_equal(search_engine("auto", preset_plan("fmm2")), "em")
  expect_equal(search_engine("em", preset_plan("fmm1")), "em")
  expect_equal(search_engine("optimizer", preset_plan("fma")), "optimizer")
  st <- fmm_starts()
  expect_equal(st$stage1, "auto")
  expect_error(fmm_starts(em_iter = 0), "em_iter")
  expect_error(fmm_starts(stage1 = "newton"), "should be one of")
  expect_output(print(st), "search = auto")

  skip_if_no_openmx()
  # fmm1: classes differ only in the factor mean, where EM is slow. With a
  # low ceiling the second-stage runs are handed to the optimizer, and the
  # result is the one the optimizer search finds on its own.
  d <- simulate_fmm(n = 400, props = c(0.6, 0.4), intercepts = rep(3, 6),
                    factor_mean = c(0, 2.5), seed = 21)
  ind <- paste0("y", 1:6)
  em <- fit_fmm_single(d, ind, k = 2, model = "fmm1",
                       starts = fmm_starts(10, 3, seed = 1, em_max_iter = 60))
  op <- fit_fmm_single(d, ind, k = 2, model = "fmm1",
                       starts = fmm_starts(6, 3, seed = 1, stage1 = "optimizer"))
  expect_equal(em$control$engine, "em")
  expect_equal(em$loglik, op$loglik, tolerance = 1e-7)
  expect_true(em$status$converged)
})

test_that("an EM run in which a class empties is discarded, not fatal", {
  skip_if_no_openmx()
  ind <- paste0("y", 1:6)
  vi <- internal_names(6)
  X <- stats::setNames(small_sim(150)[ind], vi)
  plan <- preset_plan("lpa")
  start <- OpenMx::omxGetParameters(
    build_mixture_model(X, vi, 2L, plan, base_values(X, 2L, plan, 1L)))
  # put the second class far outside the data: it gets no observations
  start[grepl("^nu_.*_c2$", names(start))] <- 1e4
  map <- par_map(names(start), 2L, vi)
  r <- em_run(par_from_vector(start, map), loglik_data(X), plan, max_iter = 20L)
  expect_identical(r$ll, -Inf)
  expect_false(r$converged)
  # supplied as an extra start, it does not stop the fit
  fit <- fit_fmm_single(stats::setNames(X, ind), ind, k = 2, model = "lpa",
                        starts = fmm_starts(4, 3, seed = 1), init = list(start))
  expect_true(is.finite(fit$loglik))
  expect_true(any(fit$starts_log$anchor %in% "supplied"))
})

test_that("anchors of fmm1 and fmm2 spread the classes along the factor", {
  ind <- paste0("y", 1:6)
  vi <- internal_names(6)
  X <- stats::setNames(small_sim(300)[ind], vi)
  spread <- function(model, fun, n = 40L) {
    plan <- preset_plan(model)
    base <- OpenMx::omxGetParameters(
      build_mixture_model(X, vi, 3L, plan, base_values(X, 3L, plan, 1L)))
    out <- t(vapply(seq_len(n), function(s) {
      set.seed(s)
      fun(base, X, 3L, vi, plan)
    }, base))
    list(base = base, starts = out)
  }
  for (model in c("fmm1", "fmm2")) {
    for (fun in list(exemplar_values, uniform_values)) {
      s <- spread(model, fun)
      alpha <- s$starts[, grepl("^alpha", colnames(s$starts)), drop = FALSE]
      # the factor means differ from start to start, widely: with invariant
      # intercepts they are what separates the classes
      expect_gt(min(apply(alpha, 2, stats::sd)), 1, label = model)
      # the shared intercepts follow the level of the first class
      nu <- s$starts[, grepl("^nu", colnames(s$starts)), drop = FALSE]
      expect_gt(min(apply(nu, 2, stats::sd)), 0.05, label = model)
      expect_true(all(is.finite(s$starts)))
    }
  }
  # free factor variances are varied by the uniform anchor of fmm2
  s <- spread("fmm2", uniform_values)
  psi <- s$starts[, grepl("^psi", colnames(s$starts)), drop = FALSE]
  expect_true(all(psi >= 1 / 100 & psi <= 4))
  expect_true(any(psi < 0.1))
  expect_gt(min(apply(psi, 2, stats::sd)), 0.3)

  # presets with class-specific intercepts are placed through them, as
  # before, and the anchors draw no further random numbers
  plan <- preset_plan("fma")
  base <- OpenMx::omxGetParameters(
    build_mixture_model(X, vi, 3L, plan, base_values(X, 3L, plan, 1L)))
  set.seed(5)
  u <- uniform_values(base, X, 3L, vi, plan)
  after <- stats::runif(1)
  set.seed(5)
  invisible(stats::runif(sum(grepl("^nu", names(base))) + sum(grepl("^theta", names(base)))))
  expect_identical(stats::runif(1), after)
  expect_identical(u[grepl("^lambda", names(u))], base[grepl("^lambda", names(base))])
})

test_that("the reported solution is the final-stage start with the best loglikelihood", {
  skip_if_no_openmx()
  d <- small_sim(200)
  ind <- paste0("y", 1:6)
  # an overextracted model with class-specific variances: some final-stage
  # runs end at a boundary and do not converge cleanly
  fit <- fit_fmm_single(d, ind, k = 4, model = "fma",
                        starts = fmm_starts(12, 4, seed = 3))
  lg <- fit$starts_log
  final_stage <- lg$minus2ll[lg$stage == 2L]
  # no final-stage start has a higher loglikelihood than the one reported,
  # whatever the status of its run
  expect_true(-2 * fit$loglik <= min(final_stage) + 1e-3)
  # convergence is reported separately and does not enter the choice
  expect_type(fit$status$converged, "logical")
  # without the repeated final pass the loglikelihood is no higher
  plain <- fit_fmm_single(d, ind, k = 4, model = "fma",
                          starts = fmm_starts(12, 4, seed = 3, try_hard = FALSE))
  expect_true(plain$loglik <= fit$loglik + 1e-3)
})
