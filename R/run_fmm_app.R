#' Launch the fmmflow Shiny app
#'
#' Opens an interactive interface to the full fmmflow workflow: upload data
#' (CSV or SPSS .sav) or use the packaged demo, select indicators, check the
#' data, fit a preset across a range of class counts with multiple random
#' starts, compare fit indices, inspect profiles and classification quality,
#' run a bootstrapped LRT, and download tables, plots, and classified data.
#'
#' Requires the suggested packages \pkg{shiny} and \pkg{DT} (and
#' \pkg{haven} for reading .sav files).
#'
#' @param ... Passed on to [shiny::runApp()] (e.g. `port`, `launch.browser`).
#' @return Called for its side effect (runs the app; blocks until closed).
#' @examples
#' if (interactive()) {
#'   run_fmm_app()
#' }
#' @export
run_fmm_app <- function(...) {
  for (p in c("shiny", "DT")) {
    if (!requireNamespace(p, quietly = TRUE)) {
      stop("Package '", p, "' is required for the app. ",
           "Install it with install.packages(\"", p, "\").", call. = FALSE)
    }
  }
  app_dir <- system.file("shiny", package = "fmmflow")
  if (!nzchar(app_dir)) {
    stop("Shiny app not found; reinstall fmmflow.", call. = FALSE)
  }
  shiny::runApp(app_dir, ...)
}
