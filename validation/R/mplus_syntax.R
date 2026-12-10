# Mplus input generation for the fmmflow presets.
#
# Every parameter type is written out in every class-specific section, with
# equality labels where a preset holds it invariant, so that no Mplus default
# decides what is equal across classes. The specification table below is
# written independently of the package's internal `preset_plan()`: the
# benchmark compares two separately coded statements of the same models.

preset_spec <- function(model, residuals = c("varying", "equal")) {
  residuals <- match.arg(residuals)
  spec <- switch(model,
    lpa  = list(factor = FALSE, lambda = NA,     nu = "vary", alpha = NA,
                psi = NA,     theta = residuals),
    fmm1 = list(factor = TRUE,  lambda = "inv",  nu = "inv",  alpha = "vary",
                psi = "fix",  theta = "equal"),
    fmm2 = list(factor = TRUE,  lambda = "inv",  nu = "inv",  alpha = "vary",
                psi = "vary", theta = "equal"),
    fmm3 = list(factor = TRUE,  lambda = "inv",  nu = "vary", alpha = "fix",
                psi = "fix",  theta = "equal"),
    fmm4 = list(factor = TRUE,  lambda = "vary", nu = "vary", alpha = "fix",
                psi = "fix",  theta = residuals),
    fma  = list(factor = TRUE,  lambda = "inv",  nu = "vary", alpha = "fix",
                psi = "fix",  theta = residuals),
    stop("unknown preset: ", model)
  )
  spec$model <- model
  spec
}

# Number of free parameters implied by a specification (J indicators, k classes).
preset_npar <- function(spec, J, k) {
  n <- k - 1L                                              # class weights
  n <- n + if (identical(spec$nu, "vary")) k * J else J    # intercepts
  n <- n + if (identical(spec$theta, "varying")) k * J else J
  if (spec$factor) {
    n <- n + if (identical(spec$lambda, "vary")) k * J else J
    if (identical(spec$alpha, "vary")) n <- n + (k - 1L)
    if (identical(spec$psi, "vary")) n <- n + (k - 1L)
  }
  n
}

mplus_model_block <- function(spec, k, y = paste0("y", 1:6)) {
  J <- length(y)
  ys <- paste(y, collapse = " ")
  lab <- function(prefix) sprintf("(%s1-%s%d)", prefix, prefix, J)
  out <- "%OVERALL%"
  if (spec$factor) {
    out <- c(out, sprintf("G BY %s* %s;", y[1], paste(y[-1], collapse = " ")),
             "G@1;", "[G@0];")
  }
  for (ci in seq_len(k)) {
    out <- c(out, sprintf("%%c#%d%%", ci))
    if (spec$factor) {
      by <- sprintf("G BY %s* %s", y[1], paste(y[-1], collapse = " "))
      out <- c(out, if (spec$lambda == "inv") paste0(by, " ", lab("l"), ";")
                    else paste0(by, ";"))
      out <- c(out, if (spec$alpha == "vary" && ci > 1L) "[G*];" else "[G@0];")
      out <- c(out, if (spec$psi == "vary" && ci > 1L) "G*;" else "G@1;")
    }
    out <- c(out, if (spec$nu == "inv") sprintf("[%s] %s;", ys, lab("n"))
                  else sprintf("[%s];", ys))
    out <- c(out, if (spec$theta == "equal") sprintf("%s %s;", ys, lab("t"))
                  else sprintf("%s;", ys))
  }
  out
}

mplus_input <- function(spec, k, data_file, names, y = paste0("y", 1:6),
                        starts = c(400L, 100L), estimator = "MLR",
                        idvar = NULL, missing = NULL, output = "TECH1",
                        savedata = NULL, processors = 4L, title = NULL) {
  title <- title %||% sprintf("%s, %s residual variances, %d class(es)",
                              spec$model, spec$theta, k)
  # one Mplus statement, wrapped well inside the 90-character input limit
  stmt <- function(keyword, words) {
    strwrap(paste0(keyword, " = ", paste(words, collapse = " "), ";"),
            width = 75, indent = 2, exdent = 6)
  }
  c(paste0("TITLE: ", title, ";"),
    sprintf("DATA: FILE = %s;", data_file),
    "VARIABLE:",
    stmt("NAMES", names),
    stmt("USEVARIABLES", y),
    if (!is.null(idvar)) sprintf("  IDVARIABLE = %s;", idvar),
    if (!is.null(missing)) sprintf("  MISSING = %s;", missing),
    sprintf("  CLASSES = c(%d);", k),
    "ANALYSIS:",
    "  TYPE = MIXTURE;",
    sprintf("  ESTIMATOR = %s;", estimator),
    sprintf("  STARTS = %d %d;", starts[1], starts[2]),
    "  STITERATIONS = 20;",
    sprintf("  PROCESSORS = %d;", processors),
    "MODEL:",
    paste0("  ", mplus_model_block(spec, k, y)),
    if (!is.null(output)) sprintf("OUTPUT: %s;", output),
    if (!is.null(savedata)) c("SAVEDATA:", sprintf("  FILE = %s;", savedata),
                              "  SAVE = CPROB;")
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a
