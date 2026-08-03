test_that("the shiny app source ships and parses", {
  app <- system.file("shiny", "app.R", package = "fmmflow")
  if (!nzchar(app)) {
    app <- file.path(testthat::test_path(), "..", "..", "inst", "shiny",
                     "app.R")
  }
  expect_true(file.exists(app))
  expect_silent(parse(app))
})

test_that("invalid random-starts inputs do not kill the fit observer", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("DT")
  app <- system.file("shiny", "app.R", package = "fmmflow")
  if (!nzchar(app)) {
    app <- file.path(testthat::test_path(), "..", "..", "inst", "shiny",
                     "app.R")
  }
  shiny::testServer(shiny::shinyAppFile(app), {
    session$setInputs(data_source = "demo",
                      indicators = paste0("y", 1:6),
                      preset = "fma", residuals = "varying",
                      classes = c(1, 2), with_lpa = FALSE,
                      n_initial = NA, n_final = 4, seed = 1,
                      na_action = "fiml")
    expect_no_error(session$setInputs(fit = 1))   # empty initial-starts box
    expect_null(rv$run)
    session$setInputs(n_initial = 4, n_final = 8) # final > initial
    expect_no_error(session$setInputs(fit = 2))
    expect_null(rv$run)
  })
})
