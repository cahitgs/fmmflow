# fmmflow 0.2.0

* A fit now reports three things separately: whether the optimizer
  converged, whether the best loglikelihood was replicated, and whether
  the solution is admissible. `fit_table()` gains the columns
  `replicated`, `admissible`, and `smallest_class_n`; `print()` shows
  the three as separate lines together with the class counts; and each
  fit carries a `diagnostics` element (parameters at a bound, largest
  absolute gradient, positive-definiteness and condition number of the
  information matrix), printed by `summary()`.
* `fmm_starts()` gains `min_reps` (default 3): the number of random
  final-stage starts that must reach the best loglikelihood before a
  solution is called replicated. With two final-stage starts a solution
  can no longer be reported as replicated. Starts that are not random
  (those placed next to the solution of the smaller model, and supplied
  ones) are run in addition to the `n_final` random ones and are not
  counted: they can supply the solution, but they are not independent
  attempts.
* Convergence is checked against the analytic gradient. The optimizer
  differentiates numerically and can report a converged status while a
  variance is still moving toward its bound. A final pass now counts as
  converged only if, in addition to a status of 0 or 1, a Newton step
  from its end point would raise the loglikelihood by less than the
  replication tolerance (`diagnostics$ll_gain`); a pass that fails is
  repeated from its end point, at most twice.
* The random starts of `fmm1` and `fmm2` now place the classes along the
  factor (factor means, and for `fmm2` factor variances). Before, the
  exemplar and uniform anchors moved class-specific intercepts only,
  which these two presets do not have, so their starts hardly differed
  from one another and replication came almost for free.
* `coef()` and `vcov()` are in the same order.
* When a class has too few members to estimate its own parameters, the
  outer-product matrix of the scores is singular and the sandwich gives
  standard errors of zero. This is now detected
  (`diagnostics$scores_pd`), noted with the solution, and such a robust
  standard error is reported as missing.
* The orientation of the factor is fixed after estimation: loadings are
  reported so that they sum to a positive number (class by class for
  `fmm4`). Previously the orientation depended on the starting values.
* Any column name can be used for an indicator, including names with
  dots or spaces. Models are fitted under internal variable names and
  reported under the user's names. Parameter labels in `estimates` now
  carry the reported class number, so label and `class` column agree.
* Optimizer status codes 5, 6, and 7 were described with the wrong
  wording (5 is a non-convex Hessian, 6 a failure of the first-order
  conditions). The classification of a status as converged or not was
  unaffected.
* The multistart search is now run by the EM algorithm, whose M-steps
  are in closed form for all presets; the final estimates still come
  from 'OpenMx', started at the best solution of the search (the
  information matrix, the standard errors, and the diagnostics are
  computed from the casewise scores; see below). A start costs a fraction
  of what it cost before, so much larger budgets are practical: models
  that took 11 and 20 minutes with 200 optimizer starts now take under
  30 seconds with 200 EM starts and end at the same loglikelihood.
  `fmm_starts()` gains `stage1` (`"auto"`, `"em"`, `"optimizer"`),
  `em_iter`, and `em_max_iter`. Second-stage EM runs that have not
  converged within `em_max_iter` iterations are finished by the
  optimizer. `fmm_starts(stage1 = "optimizer")` together with
  `fit_fmm(nested = FALSE)` gives the search of 0.1.x.
* The second stage of the EM search is accelerated by SQUAREM, which
  reaches the same loglikelihood in a fraction of the EM steps and
  converges for overextracted models on which plain EM does not within
  20,000 steps.
* Standard errors, the gradient, and the diagnostics of the information
  matrix are now computed from the casewise scores, which are written
  in closed form; the observed information is the numerically
  differentiated analytic gradient. In 0.1.x they came from OpenMx's
  numerical Hessian, which differentiates the loglikelihood twice and
  loses accuracy when the information matrix is ill-conditioned: for a
  weakly identified model of the benchmark its standard errors were off
  by a factor of two to four, while the new ones equal the Mplus values
  to three decimals. For well-conditioned models the two agree (to
  about 0.03% on the benchmark model). The final optimizer pass no
  longer computes a Hessian, which makes a fit several times faster.
  A condition number above one million is noted with the solution.
* Nested starts: when consecutive class counts are fitted in one
  `fit_fmm()` run, the search for the k-class model also starts next to
  the (k - 1)-class solution, with each of its classes split in two.
  `fit_fmm_single()` gains `nest_from`; `starts_log` gains the columns
  `anchor` (how a start was generated) and `iterations`.
* `blrt()`: when several class counts are tested in one call, the
  bootstrap samples of the second and later tests no longer depend on
  whether the draws run in the calling session or on a cluster (the
  seeds of all tests are drawn before the first draw is run). Results
  obtained on a cluster, or with one class count per call, are
  unchanged.
* `blrt()` now works against local solutions inside the bootstrap and
  documents what it did. In every draw the (k - 1)-class model is also
  started at the generating values and the k-class model next to the
  (k - 1)-class solution; replication of both among their random starts
  is recorded; a draw whose lack of replication could change the
  p-value, or whose statistic is negative, is refitted with doubled
  starts (`max_refits`). Draws that stay unreplicated are kept, and the
  p-value comes with two sensitivity values. The refits supply the
  yardstick: `refit_gain_max` is the largest change that doubling the
  starts produced in a bootstrap statistic, and `p_lower` and `p_upper`
  are the p-values obtained when every unreplicated draw is moved by
  that amount (with `max_refits = 0`, when every unreplicated draw is
  counted on the other side of the observed statistic). They are not
  bounds: replication with a few starts does not exclude a local
  solution.
  `T_boot_max` is the largest bootstrap statistic found. The result
  also reports `n_nonreplicated`, `n_negative`, `n_refitted`, and
  `n_inadmissible` (draws in which the larger model ended with a
  variance at its bound or an empty class), and carries a per-draw
  record (`attr(x, "draws")`). `blrt()` warns when an observed solution
  is not admissible, because the statistic then does not compare two
  proper solutions; this is the usual case for an overextracted model
  with class-specific residual variances, whose likelihood is
  unbounded. The default budget is 40 initial and 8 final-stage starts
  (the default of Mplus for the k-class model) instead of 4 and 1, the
  bootstrap fits skip the Hessian, bootstrap samples carry the
  missing-data pattern of the data, and `cores` spreads the draws over
  processes.
* The reported solution is now the final-stage start with the highest
  loglikelihood, whatever the status of its optimizer run; convergence
  is judged afterwards, on the final pass, and reported next to
  replication and admissibility. In 0.1.x a start that had converged
  cleanly was preferred to one with a higher loglikelihood that had
  not, so the loglikelihood reported was not always the best one found.
  Among starts that reach the best value, one that converged is still
  preferred.
* `fmm_starts(try_hard = TRUE)` now repeats a final pass that did not
  converge from its end point, at most twice, instead of calling
  `OpenMx::mxTryHard()`. The randomly perturbed restarts of
  `mxTryHard()` could take many minutes on a degenerate solution (one
  bootstrap draw of the tutorial example took more than 20 minutes) and
  made the result depend on the state of the random number generator.
* Robust (sandwich) standard errors are reported next to the
  maximum-likelihood ones: `estimates` gains the column `se_robust`,
  `vcov()` returns either covariance matrix, and each fit carries the
  scaling correction factor of the loglikelihood (`scaling`). The robust
  standard errors are the estimator Mplus reports under
  `ESTIMATOR = MLR`; in the benchmark they reproduce the Mplus values
  (see `validation/`). They correct the standard errors for a model that
  does not hold exactly, not the estimates.
* New `classification_error()` returns the classification probabilities
  of the assigned class given the latent class and their logits, and
  new `bch_weights()` returns the BCH weights. These are the inputs of
  the classification-error-corrected three-step and BCH approaches. The
  classification probabilities equal the table Mplus prints, and BCH and
  three-step analyses computed from them reproduce the results of the
  Mplus `AUXILIARY` options `BCH` and `R3STEP`
  (`validation/40_bch_three_step.R`).
* New `shape_level()` describes how much of the difference between the
  class profiles of a fitted model is level (along the factor loadings,
  or overall elevation) and how much is shape. Classes with different
  intercepts can differ in either; this puts a number on it.
* New `compare_classes()` lays out how the classes of two fitted models
  correspond: the distance between their implied profiles and, for
  models fitted to the same rows, the cross-tabulation of the modal
  assignments. The reporting order of classes is deterministic within a
  model, but "class 1" need not be the same profile in two models.
* The loglikelihood of all presets is now also available as plain R
  code that shares nothing with the OpenMx model but the parameter
  labels. It supplies the casewise scores for the robust standard
  errors and is tested to agree with OpenMx for every preset, with and
  without missing data.
* New data set `fmm_sim2`, a second simulated example under harder
  conditions: overlapping classes of unequal size, 10% missing values,
  a covariate that predicts class membership, and a distal outcome. Its
  help page carries executable examples of the BCH and three-step
  analyses, with the generating values to compare them with.
* The printed result of `blrt()` comes in two blocks, the test and the
  record of the bootstrap draws, and fits a console of 80 columns.
* The vignette and the README follow the workflow of this version:
  the three flags, the follow-up checks after comparing LPA and FMA,
  both standard errors, classification error, and the likelihood ratio
  test with its record.
* `simulate_fmm()` can generate the populations of all presets:
  class-specific loadings and residual standard deviations, class-specific
  factor means and standard deviations, values missing completely at
  random, and a non-normal generating distribution. The population
  parameters are attached to the result. The defaults, and therefore
  `fmm_sim`, are unchanged.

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
