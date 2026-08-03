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

test_that("indicator names unusable for estimation are rejected early", {
  d <- fmm_sim
  names(d)[1:2] <- c("Soru 1", "soru.2")
  expect_error(check_fmm_data(d, c("Soru 1", "soru.2")), "letters, digits")
  expect_error(fit_fmm_single(d, c("Soru 1", "soru.2"), k = 1),
               "letters, digits")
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
