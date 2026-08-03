#' Check data readiness for factor mixture modeling
#'
#' Validates a data frame and a set of indicator variables before model
#' fitting: existence, name validity (letters, digits, and underscores only,
#' starting with a letter -- spaces and dots break estimation), numeric type,
#' non-zero variance, missingness, and sample size. Hard violations raise
#' errors; softer concerns are collected as notes and emitted as warnings.
#'
#' @param data A data frame containing the indicator variables.
#' @param indicators Character vector of at least two indicator column names.
#' @param min_n Minimum recommended number of complete cases; a note is added
#'   when fewer are available.
#' @param allow_missing If `FALSE`, incomplete rows raise an error rather
#'   than a note.
#'
#' @return An object of class `fmm_check`: a list with elements `valid`,
#'   `indicators`, `n_total`, `n_complete`, `n_incomplete`,
#'   `missing_by_indicator`, `prop_missing_by_indicator`,
#'   `indicator_summary` (a data frame of descriptives), and `notes`.
#'
#' @examples
#' chk <- check_fmm_data(fmm_sim, paste0("y", 1:6))
#' chk
#' @export
check_fmm_data <- function(data, indicators, min_n = 100L, allow_missing = TRUE) {
  if (!is.data.frame(data)) {
    stop("`data` must be a data frame.", call. = FALSE)
  }
  if (!is.character(indicators) || length(unique(indicators)) < 2L) {
    stop("`indicators` must name at least two distinct columns.", call. = FALSE)
  }
  if (anyDuplicated(indicators)) {
    stop("`indicators` contains duplicated names.", call. = FALSE)
  }
  missing_cols <- setdiff(indicators, names(data))
  if (length(missing_cols)) {
    stop("Indicator(s) not found in `data`: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  assert_indicator_names(indicators)
  x <- data[indicators]
  not_num <- indicators[!vapply(x, is.numeric, logical(1))]
  if (length(not_num)) {
    stop("Indicator(s) must be numeric: ", paste(not_num, collapse = ", "),
         call. = FALSE)
  }

  notes <- character()
  n_total <- nrow(x)
  cc <- stats::complete.cases(x)
  n_complete <- sum(cc)
  n_incomplete <- n_total - n_complete
  if (!allow_missing && n_incomplete > 0L) {
    stop(n_incomplete, " incomplete row(s) present but `allow_missing = FALSE`.",
         call. = FALSE)
  }

  n_missing <- vapply(x, function(col) sum(is.na(col)), integer(1))
  prop_missing <- if (n_total > 0) n_missing / n_total else n_missing * NA_real_

  sds <- vapply(x, function(col) stats::sd(col, na.rm = TRUE), numeric(1))
  zero_var <- indicators[!is.na(sds) & sds == 0]
  if (length(zero_var)) {
    stop("Indicator(s) with zero variance: ", paste(zero_var, collapse = ", "),
         call. = FALSE)
  }

  if (n_complete < min_n) {
    notes <- c(notes, paste0("Only ", n_complete, " complete case(s); ",
                             "mixture models are unstable in small samples (recommended >= ",
                             min_n, ")."))
  }
  high_miss <- indicators[prop_missing > 0.25]
  if (length(high_miss)) {
    notes <- c(notes, paste0("More than 25% missing on: ",
                             paste(high_miss, collapse = ", "), "."))
  }
  n_unique <- vapply(x, function(col) length(unique(col[!is.na(col)])), integer(1))
  cat_like <- indicators[n_unique <= 5L]
  if (length(cat_like)) {
    notes <- c(notes, paste0("Indicator(s) with 5 or fewer distinct values ",
                             "(treated as continuous by fmmflow): ",
                             paste(cat_like, collapse = ", "), "."))
  }
  bad_suffix <- indicators[grepl("_c[0-9]+$", indicators)]
  if (length(bad_suffix)) {
    notes <- c(notes, paste0("Indicator name(s) ending in '_c<digits>' can be ",
                             "confused with class-specific parameter labels: ",
                             paste(bad_suffix, collapse = ", "), "."))
  }

  for (msg in notes) warning(msg, call. = FALSE)

  indicator_summary <- data.frame(
    indicator = indicators,
    mean = vapply(x, function(col) mean(col, na.rm = TRUE), numeric(1)),
    sd = sds,
    min = vapply(x, function(col) suppressWarnings(min(col, na.rm = TRUE)), numeric(1)),
    max = vapply(x, function(col) suppressWarnings(max(col, na.rm = TRUE)), numeric(1)),
    n_unique = n_unique,
    n_missing = n_missing,
    row.names = NULL
  )

  structure(list(
    valid = TRUE,
    indicators = indicators,
    n_total = n_total,
    n_complete = n_complete,
    n_incomplete = n_incomplete,
    missing_by_indicator = n_missing,
    prop_missing_by_indicator = prop_missing,
    indicator_summary = indicator_summary,
    notes = notes
  ), class = "fmm_check")
}

#' @export
print.fmm_check <- function(x, digits = 3, ...) {
  cat("fmmflow data check\n")
  cat("  Indicators:  ", paste(x$indicators, collapse = ", "), "\n", sep = "")
  cat("  Rows:        ", x$n_total, " total, ", x$n_complete, " complete, ",
      x$n_incomplete, " incomplete\n", sep = "")
  cat("  Descriptives:\n")
  tab <- x$indicator_summary
  tab[c("mean", "sd", "min", "max")] <- lapply(tab[c("mean", "sd", "min", "max")],
                                               round, digits = digits)
  print(tab, row.names = FALSE)
  if (length(x$notes)) {
    cat("  Notes:\n")
    for (msg in x$notes) cat("   - ", msg, "\n", sep = "")
  } else {
    cat("  No concerns detected.\n")
  }
  invisible(x)
}
