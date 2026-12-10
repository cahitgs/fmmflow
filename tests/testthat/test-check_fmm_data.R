test_that("check_fmm_data validates structural errors", {
  expect_error(check_fmm_data(list(a = 1), "a"), "data frame")
  expect_error(check_fmm_data(fmm_sim, "y1"), "at least two")
  expect_error(check_fmm_data(fmm_sim, c("y1", "y1")), "at least two")
  expect_error(check_fmm_data(fmm_sim, c("y1", "nope")), "not found")
  d <- fmm_sim
  d$txt <- "a"
  expect_error(check_fmm_data(d, c("y1", "txt")), "numeric")
  d$const <- 1
  expect_error(check_fmm_data(d, c("y1", "const")), "zero variance")
})

test_that("any column name is accepted, including dots and spaces", {
  d <- fmm_sim
  odd <- c("Soru 1", "soru.2", "item_c2", "3rd", "y5", "y.6")
  names(d)[2:7] <- odd
  chk <- check_fmm_data(d, odd)
  expect_s3_class(chk, "fmm_check")
  expect_equal(chk$indicators, odd)
  expect_error(check_fmm_data(d, c("y5", "")), "non-empty|not found")
})

test_that("results are reported under the user's indicator names", {
  skip_if_no_openmx()
  d <- small_sim(200)
  odd <- c("Soru 1", "soru.2", "item_c2", "3rd", "y5", "y.6")
  ref <- fit_fmm_single(d, paste0("y", 1:6), k = 2, model = "fma",
                        starts = tiny_starts())
  names(d)[2:7] <- odd
  fit <- fit_fmm_single(d, odd, k = 2, model = "fma", starts = tiny_starts())
  # the names change nothing about the solution
  expect_equal(fit$loglik, ref$loglik, tolerance = 1e-10)
  expect_equal(fit$estimates$estimate, ref$estimates$estimate, tolerance = 1e-8)
  expect_equal(fit$indicators, odd)
  expect_named(fit$data, odd)
  expect_equal(rownames(fit$sigma[[1]]), odd)
  lam <- fit$estimates[fit$estimates$matrix == "lambda", ]
  expect_equal(lam$indicator, odd)
  expect_equal(lam$label, paste0("lambda_", odd))
  # an indicator called item_c2 is not mistaken for a class-2 parameter
  expect_true(all(is.na(lam$class)))
  nu <- fit$estimates[fit$estimates$matrix == "nu" &
                        fit$estimates$indicator == "item_c2", ]
  expect_equal(nu$class, 1:2)
  expect_equal(nu$label, c("nu_item_c2_c1", "nu_item_c2_c2"))
  expect_named(fmm_augment(fit), c(odd, ".class", ".prob_max", ".prob1", ".prob2"))
  expect_s3_class(plot_profiles(fit), "ggplot")
})

test_that("letter/digit/underscore names (non-ASCII letters included) pass", {
  d <- fmm_sim
  nm <- paste0("Kayg\u0131_", 1:6)  # Turkish dotless-i via escape (keeps file ASCII)
  names(d)[1:6] <- nm
  chk <- check_fmm_data(d, nm)
  expect_s3_class(chk, "fmm_check")
})

test_that("check_fmm_data reports missingness and allow_missing", {
  d <- fmm_sim
  d$y1[1:10] <- NA
  chk <- suppressWarnings(check_fmm_data(d, paste0("y", 1:6)))
  expect_s3_class(chk, "fmm_check")
  expect_equal(chk$n_incomplete, 10)
  expect_equal(unname(chk$missing_by_indicator["y1"]), 10L)
  expect_error(check_fmm_data(d, paste0("y", 1:6), allow_missing = FALSE),
               "incomplete")
})

test_that("check_fmm_data warns on soft concerns", {
  d <- fmm_sim[1:50, ]
  expect_warning(check_fmm_data(d, paste0("y", 1:6), min_n = 100),
                 "complete case")
  d2 <- fmm_sim
  d2$bin <- rep(c(0, 1), length.out = nrow(d2))
  expect_warning(check_fmm_data(d2, c("y1", "bin")), "distinct values")
})

test_that("print.fmm_check renders", {
  chk <- check_fmm_data(fmm_sim, paste0("y", 1:6))
  expect_output(print(chk), "fmmflow data check")
  expect_output(print(chk), "700 total")
})
