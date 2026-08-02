test_that("the shiny app source ships and parses", {
  app <- system.file("shiny", "app.R", package = "fmmflow")
  if (!nzchar(app)) {
    app <- file.path(testthat::test_path(), "..", "..", "inst", "shiny",
                     "app.R")
  }
  expect_true(file.exists(app))
  expect_silent(parse(app))
})
