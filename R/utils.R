# Internal numerical and bookkeeping helpers.

softmax <- function(x) {
  z <- exp(x - max(x))
  z / sum(z)
}

# Row-wise log(sum(exp(m))) for a matrix, guarding -Inf rows.
logsumexp_rows <- function(m) {
  mx <- apply(m, 1, max)
  bad <- !is.finite(mx)
  out <- mx + log(rowSums(exp(m - mx)))
  out[bad] <- -Inf
  out
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Indicator names must survive both base-R data-frame conversions (which
# mangle non-syntactic names) and OpenMx model naming (which rejects '.').
# Safe set: letters in any script, digits, underscores, starting with a letter.
assert_indicator_names <- function(indicators) {
  bad <- indicators[!grepl("^\\p{L}[\\p{L}0-9_]*$", indicators, perl = TRUE)]
  if (length(bad)) {
    stop("Indicator name(s) not usable for estimation: ",
         paste(sQuote(bad), collapse = ", "),
         ". Use only letters, digits, and underscores, starting with a letter",
         " (no spaces or dots). Rename the columns first, e.g. ",
         "names(data) <- gsub(\"[^A-Za-z0-9_]\", \"_\", names(data)).",
         call. = FALSE)
  }
  invisible(indicators)
}

# OpenMx status codes considered converged.
mx_status_ok <- function(code) {
  !is.null(code) && length(code) == 1L && is.finite(code) && code %in% c(0, 1)
}

mx_status_text <- function(code) {
  if (is.null(code) || length(code) != 1L || !is.finite(code)) return("error before completion")
  switch(as.character(code),
    "0" = "OK",
    "1" = "OK (optimality uncertain, green)",
    "2" = "linear constraints infeasible",
    "3" = "nonlinear constraints infeasible",
    "4" = "major iteration limit reached",
    "5" = "not converged (iteration limit)",
    "6" = "not convex (red)",
    "7" = "constraints not satisfied",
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
