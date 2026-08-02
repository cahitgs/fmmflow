# OpenMx installation for fmmflow development (Windows, R 4.6.x)
#
# BACKGROUND (2026-08-02): the current CRAN Windows binaries are broken as a
# pair: OpenMx 2.22.11 (built 2026-07-30) imports the oneTBB runtime symbol
#   _ZN3tbb6detail2r17observeERNS0_2d123task_scheduler_observerEb
# from RcppParallel.dll, but RcppParallel 6.2.0 (rebuilt 2026-07-31) no
# longer exports it -> library(OpenMx) fails with
#   "LoadLibrary failure: The specified procedure could not be found."
# Diagnosis: objdump -p on both DLLs (see the fmmflow session notes).
#
# WORKAROUND: install the last known-good pair from the dated Posit
# snapshot. Re-check CRAN occasionally; once OpenMx is rebuilt against
# RcppParallel >= 6.2.0 this pin can be dropped.
#
# IMPORTANT: do not let update.packages() bump RcppParallel while pinned.

lib <- "C:/Users/tekno/AppData/Local/R/win-library/4.6"
locks <- list.files(lib, "^00LOCK", full.names = TRUE)
if (length(locks)) unlink(locks, recursive = TRUE, force = TRUE)

install.packages(c("RcppParallel", "OpenMx"),
                 lib = lib,
                 repos = "https://packagemanager.posit.co/cran/2026-07-20",
                 type = "win.binary")

library(OpenMx)
cat("OpenMx", as.character(packageVersion("OpenMx")),
    "| RcppParallel", as.character(packageVersion("RcppParallel")), "\n")

# smoke test: a one-variable saturated model must run with status 0
set.seed(1)
m <- mxModel("t",
  mxData(data.frame(x = rnorm(50)), type = "raw"),
  mxMatrix("Full", 1, 1, TRUE, 0, name = "M"),
  mxMatrix("Diag", 1, 1, TRUE, 1, name = "S"),
  mxExpectationNormal("S", "M", dimnames = "x"),
  mxFitFunctionML())
f <- mxRun(m, silent = TRUE)
stopifnot(f$output$status$code %in% c(0, 1))
cat("OpenMx smoke test OK (status", f$output$status$code, ")\n")
