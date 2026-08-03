# fmmflow 0.1.1

* Shiny app: an empty or inconsistent random-starts setting (e.g. a
  cleared "Random starts" box, or final-stage starts exceeding
  initial-stage starts) crashed the whole app when "Fit models" was
  clicked, because the `fmm_starts()` validation error escaped the fit
  observer. The app now shows an error notification and stays alive.
* Indicator column names are now validated before estimation, in both
  `check_fmm_data()` and `fit_fmm_single()`: names must consist of
  letters (any script), digits, and underscores, and start with a
  letter. Previously, names containing spaces or dots passed the data
  check but every model failed with the misleading error "undefined
  columns selected" (an internal conversion silently renamed the
  columns mid-fit, and OpenMx rejects `.` in variable names). The
  check now raises a clear error with renaming advice, and the
  internal conversion no longer alters column names.

# fmmflow 0.1.0

Initial release.

* Presets `lpa`, `fmm1`-`fmm4`, `fma` built on OpenMx
  (`mxExpectationMixture`), with invariance imposed through shared
  parameter labels.
* Two-stage Mplus-style multistart driver with three rotating anchor
  strategies (k-means, random exemplar, uniform-range), full-precision
  stage-1 optimization, `mxTryHard` fallback, and per-start logging.
* FIML for missing data; posterior probabilities computed from implied
  moments and validated by reconstructing the optimizer -2LL.
* Fit indices: AIC, BIC, aBIC, CAIC, AWE, relative entropy, smallest
  class, average posterior probabilities; `fit_table()` export.
* Parametric bootstrapped LRT (`blrt()`).
* `simulate_fmm()` and the packaged `fmm_sim` dataset; Mplus
  gold-standard regression tests on `inst/extdata/fmm_demo.dat`.
* ggplot2 plots: IC elbow, class profiles, entropy.
