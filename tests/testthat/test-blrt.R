test_that("blrt returns a valid result table", {
  skip_on_cran()
  skip_if_no_openmx()
  run <- fit_fmm(small_sim(200), paste0("y", 1:6), classes = 1:2,
                 model = "lpa", starts = tiny_starts(), verbose = FALSE)
  res <- suppressWarnings(blrt(run, k = 2, n_boot = 3, seed = 1,
                               verbose = FALSE,
                               starts = fmm_starts(2, 1, seed = 1)))
  expect_s3_class(res, "fmm_blrt")
  expect_equal(res$k, 2)
  expect_true(res$T > 0)
  expect_true(res$p > 0 && res$p <= 1)
  expect_true(res$n_boot_used + res$n_failed == 3)
  expect_output(print(res), "Bootstrapped likelihood ratio test")
  expect_error(blrt(run, k = 5), "must be present")
})

test_that("blrt records replication draw by draw and refits what is not replicated", {
  skip_on_cran()
  skip_if_no_openmx()
  run <- fit_fmm(small_sim(200), paste0("y", 1:6), classes = 1:2,
                 model = "lpa", starts = fmm_starts(8, 5, seed = 1),
                 verbose = FALSE)
  res <- blrt(run, k = 2, n_boot = 4, seed = 1, verbose = FALSE,
              starts = fmm_starts(4, 3))
  expect_named(res, c("k", "T", "p", "p_lower", "p_upper", "n_boot_used",
                      "n_failed", "n_nonreplicated", "n_negative", "n_refitted",
                      "n_inadmissible", "refit_gain_max", "T_boot_max"))
  d <- attr(res, "draws")
  expect_equal(nrow(d), 4)
  expect_named(d, c("k", "draw", "seed", "ll0", "ll1", "T", "reps0", "reps1",
                    "replicated0", "replicated1", "replicated", "admissible0",
                    "admissible1", "refits", "gain0", "gain1", "n_final",
                    "error"))
  expect_equal(d$T, 2 * (d$ll1 - d$ll0))
  # a refit can only raise a loglikelihood, and only refitted draws gain
  expect_true(all(d$gain0 >= 0 & d$gain1 >= 0))
  expect_true(all(d$gain0[d$refits == 0L] == 0 & d$gain1[d$refits == 0L] == 0))
  # the yardstick: the largest change a refit produced, in either model
  gain <- max(c(d$gain0, d$gain1))
  expect_equal(res$refit_gain_max, gain)
  # replication is counted among the random final-stage starts only
  expect_true(all(d$reps1 <= d$n_final))
  expect_equal(res$n_inadmissible, sum(!d$admissible1))
  # nested models: the larger one cannot fit worse at its global maximum
  expect_true(all(d$T > -1e-3))
  # a draw counts as replicated only if both models reached their best
  # loglikelihood the required number of times
  expect_equal(d$replicated0, d$reps0 >= 3)
  expect_equal(d$replicated1, d$reps1 >= 3)
  expect_equal(d$replicated, d$replicated0 & d$replicated1)
  expect_equal(res$n_nonreplicated, sum(!d$replicated))
  expect_equal(res$p, (1 + sum(d$T >= res$T)) / (4 + 1))
  # the sensitivity values: an unreplicated k-class fit below the observed
  # statistic might belong above it, an unreplicated (k - 1)-class fit above
  # it below, if moved by the largest change that a refit produced
  expect_equal(res$p_upper,
               (1 + sum(d$T >= res$T) +
                  sum(d$T < res$T & !d$replicated1 & d$T + gain >= res$T)) / 5)
  expect_equal(res$p_lower,
               (1 + sum(d$T >= res$T &
                          !(!d$replicated0 & d$T - gain < res$T))) / 5)
  expect_true(res$p_lower <= res$p && res$p <= res$p_upper)
  expect_equal(res$T_boot_max, max(d$T))
  # same seed, same draws
  again <- blrt(run, k = 2, n_boot = 4, seed = 1, verbose = FALSE,
                starts = fmm_starts(4, 3))
  expect_equal(attr(again, "draws")$T, d$T)

  # one final-stage start can never be replicated three times: warned about,
  # every draw refitted, and the unreplicated draws are counted
  expect_warning(
    weak <- blrt(run, k = 2, n_boot = 2, seed = 1, verbose = FALSE,
                 starts = fmm_starts(2, 1), max_refits = 1L),
    "no bootstrap fit can be replicated")
  dw <- attr(weak, "draws")
  expect_equal(dw$refits, c(1L, 1L))
  expect_equal(weak$n_nonreplicated, 2)
  expect_equal(weak$refit_gain_max, max(c(dw$gain0, dw$gain1)))
  # without refits there is no yardstick: nothing was replicated, so the
  # upper bound is the largest possible
  worst <- suppressWarnings(
    blrt(run, k = 2, n_boot = 2, seed = 1, verbose = FALSE,
         starts = fmm_starts(2, 1), max_refits = 0L))
  expect_equal(worst$p_upper, 1)
  expect_true(is.na(worst$refit_gain_max))
  expect_equal(attr(worst, "draws")$refits, c(0L, 0L))
})

test_that("the default bootstrap budget is 40 initial and 8 final-stage starts", {
  st <- eval(formals(blrt)$starts)
  expect_equal(c(st$n_initial, st$n_final), c(40L, 8L))
  expect_gte(st$n_final, st$min_reps)
})

test_that("blrt warns when an observed solution is not a proper one", {
  skip_on_cran()
  skip_if_no_openmx()
  run <- fit_fmm(small_sim(200), paste0("y", 1:6), classes = 1:2,
                 model = "lpa", starts = fmm_starts(8, 5, seed = 1),
                 verbose = FALSE)
  run$fits$k2$status$admissible <- FALSE
  expect_warning(
    blrt(run, k = 2, n_boot = 1, seed = 1, verbose = FALSE,
         starts = fmm_starts(3, 3)),
    "not admissible")
})

test_that("bootstrap samples carry the missing-data pattern of the data", {
  skip_if_no_openmx()
  d <- small_sim(150)
  d$y1[1:20] <- NA
  d$y4[10:40] <- NA
  ind <- paste0("y", 1:6)
  fit <- fit_fmm_single(d, ind, k = 2, model = "lpa", starts = tiny_starts())
  set.seed(1)
  gen <- generate_from_fit(fit, fit$n, is.na(as.matrix(fit$data)))
  expect_named(gen, ind)
  expect_equal(is.na(as.matrix(gen)), is.na(as.matrix(d[ind])),
               ignore_attr = TRUE)
  # without a pattern the sample is complete
  set.seed(1)
  expect_false(anyNA(generate_from_fit(fit, fit$n)))
})

test_that("the bootstrap samples of a test do not depend on whether the draws run in the session", {
  skip_on_cran()
  skip_if_no_openmx()
  run <- fit_fmm(small_sim(200), paste0("y", 1:6), classes = 1:3,
                 model = "lpa", starts = tiny_starts(), verbose = FALSE)
  # On a cluster the session only draws the seeds: those of k = 2, then those
  # of k = 3. Without a cluster every draw sets the seed of the session, and
  # the seeds of k = 3 must still be the second batch.
  set.seed(1)
  s2 <- sample.int(1e7L, 2L)
  s3 <- sample.int(1e7L, 2L)
  res <- suppressWarnings(blrt(run, k = 2:3, n_boot = 2, seed = 1,
                               verbose = FALSE, starts = fmm_starts(2, 1)))
  d <- attr(res, "draws")
  expect_equal(d$seed[d$k == 2], s2)
  expect_equal(d$seed[d$k == 3], s3)
})
