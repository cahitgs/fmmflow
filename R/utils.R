# Internal numerical and bookkeeping helpers.

softmax <- function(x) {
  z <- exp(x - max(x))
  z / sum(z)
}

# Row-wise log(sum(exp(m))) for a matrix, guarding -Inf rows.
logsumexp_rows <- function(m) {
  mx <- m[cbind(seq_len(nrow(m)), max.col(m, ties.method = "first"))]
  bad <- !is.finite(mx)
  out <- mx + log(rowSums(exp(m - mx)))
  out[bad] <- -Inf
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Indicator names only have to identify columns: non-empty and distinct.
# Any column name that R accepts is allowed, including names with dots or
# spaces. OpenMx reserves '.' in variable names (it separates a model name
# from an object name), so every model is fitted under the internal names
# given by internal_names() and the results are reported under the user's
# own column names. This also keeps an indicator whose name ends in
# "_c<digits>" from being mistaken for a class-specific parameter label.
assert_indicator_names <- function(indicators) {
  if (!is.character(indicators) || anyNA(indicators) ||
      any(!nzchar(trimws(indicators)))) {
    stop("Indicator names must be non-empty character strings.", call. = FALSE)
  }
  if (anyDuplicated(indicators)) {
    stop("`indicators` contains duplicated names.", call. = FALSE)
  }
  invisible(indicators)
}

internal_names <- function(n) paste0("v", seq_len(n))

# User-facing parameter label: matrix, the user's indicator name where the
# parameter belongs to an indicator, and the reported class number where it
# is class-specific. `info` is parse_labels() output on the internal labels
# with a `class_reported` column added.
display_labels <- function(info, user_indicator) {
  paste0(info$matrix,
         ifelse(is.na(user_indicator), "", paste0("_", user_indicator)),
         ifelse(is.na(info$class_reported), "",
                paste0("_c", info$class_reported)))
}

# OpenMx status codes considered converged.
mx_status_ok <- function(code) {
  !is.null(code) && length(code) == 1L && is.finite(code) && code %in% c(0, 1)
}

# Short labels for the OpenMx optimizer status codes, following the wording
# of OpenMx's own messages (OpenMx:::optimizerMessages): 5 is a non-convex
# Hessian at the solution, 6 is a failure of the first-order conditions.
mx_status_text <- function(code) {
  if (is.null(code) || length(code) != 1L || !is.finite(code)) return("error before completion")
  switch(as.character(code),
    "0" = "OK",
    "1" = "OK (optimality conditions met; iterates not fully converged, green)",
    "2" = "linear constraints or bounds infeasible",
    "3" = "nonlinear constraints or bounds infeasible",
    "4" = "major iteration limit reached (blue)",
    "5" = "Hessian at the solution not convex (red)",
    "6" = "first-order optimality conditions not met (red)",
    "7" = "derivatives appear incorrect",
    "9" = "invalid optimizer input",
    "10" = "infeasible starting values",
    paste0("optimizer status ", code)
  )
}

# Parameter label constructors. A shared label across class submodels is an
# equality constraint in OpenMx, which is how measurement invariance is imposed.
lab_vec <- function(prefix, indicators, class_idx = NULL) {
  if (is.null(class_idx)) {
    paste0(prefix, "_", indicators)
  } else {
    paste0(prefix, "_", indicators, "_c", class_idx)
  }
}

lab_scalar <- function(prefix, class_idx = NULL) {
  if (is.null(class_idx)) prefix else paste0(prefix, "_c", class_idx)
}

# Parse a parameter label back into (matrix, indicator, class). Inverse of the
# constructors above; used to build tidy coefficient tables. Strips the class
# suffix first so indicator names cannot be confused with it.
parse_labels <- function(labels, indicators) {
  cls <- rep(NA_integer_, length(labels))
  has_cls <- grepl("_c[0-9]+$", labels)
  cls[has_cls] <- as.integer(sub("^.*_c([0-9]+)$", "\\1", labels[has_cls]))
  base <- sub("_c[0-9]+$", "", labels)
  mat <- sub("^(lambda|nu|theta|psi|alpha|logitpi).*$", "\\1", base)
  mat[!grepl("^(lambda|nu|theta|psi|alpha|logitpi)", base)] <- NA_character_
  ind <- sub("^(lambda|nu|theta|psi|alpha|logitpi)_?", "", base)
  ind[!nzchar(ind) | is.na(mat)] <- NA_character_
  data.frame(label = labels, matrix = mat, indicator = ind, class = cls,
             stringsAsFactors = FALSE)
}
