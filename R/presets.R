#' Model presets available in fmmflow
#'
#' fmmflow specifies latent profile and factor mixture models through named
#' presets. All factor presets use a single common factor. Measurement
#' invariance is imposed through shared 'OpenMx' parameter labels across
#' class submodels.
#'
#' The presets follow the factor mixture taxonomy of Clark et al. (2013)
#' plus the class-invariant factor mixture analysis (FMA) specification
#' (Model 3 of Morin and Marsh, 2015); Morin, Boudrias, et al. (2016)
#' discuss its boundary conditions and bifactor-based alternatives when
#' meaningful global and specific dimensions coexist. Class-varying
#' intercepts can represent level as well as shape differences between
#' classes, so whether classes reflect shape, level, or both should be
#' judged from the model-implied profiles:
#'
#' * `lpa`: latent profile analysis, no factor. Class-specific means; residual
#'   variances class-varying (`residuals = "varying"`, default) or invariant.
#' * `fmm1`: invariant loadings and intercepts; classes differ only in factor
#'   means (fixed at 0 in one class); factor variance fixed at 1; invariant
#'   residuals.
#' * `fmm2`: as `fmm1` plus class-varying factor variances (fixed at 1 in
#'   one class for identification).
#' * `fmm3`: invariant loadings; class-varying intercepts; factor mean fixed
#'   at 0 and variance fixed at 1 in all classes; invariant residuals.
#' * `fmm4`: class-varying loadings, intercepts, and (by default) residual
#'   variances; factor mean 0 and variance 1 in all classes.
#' * `fma`: Morin-style factor mixture analysis. Invariant loadings;
#'   class-varying intercepts; factor mean 0, variance 1; residual variances
#'   class-varying (default) or invariant. Note `fma` with
#'   `residuals = "equal"` is identical to `fmm3`.
#'
#' Identification. All loadings are free in every factor preset. The scale
#' of the factor is set by fixing its variance to 1 in every class; in
#' `fmm2`, whose factor variances differ between classes, the variance is
#' fixed in one class and free in the others. The location of the factor is
#' set by fixing its mean to 0 in every class when the intercepts are
#' class-specific, and in one class when they are invariant (`fmm1`,
#' `fmm2`). Mixture weights use a softmax parameterization with one class
#' as reference. The class whose factor mean and variance are fixed and the
#' reference class of the weights are positions in the order in which the
#' classes are estimated, not in the order in which they are reported:
#' classes are reported in the order chosen by `sort_by` in
#' [fit_fmm_single()], and the parameter labels of a fit carry the reported
#' class numbers. The sign of the factor is fixed after estimation (see
#' [fit_fmm_single()]).
#'
#' @return `fmm_presets()` returns a data frame describing each preset. In
#'   its columns `factor_mean` and `factor_variance`, "c1" is the first
#'   class in estimation order.
#' @examples
#' fmm_presets()
#' @export
fmm_presets <- function() {
  data.frame(
    preset = c("lpa", "fmm1", "fmm2", "fmm3", "fmm4", "fma"),
    factor = c(FALSE, TRUE, TRUE, TRUE, TRUE, TRUE),
    loadings = c(NA, "invariant", "invariant", "invariant", "class-varying",
                 "invariant"),
    intercepts = c("class-varying", "invariant", "invariant", "class-varying",
                   "class-varying", "class-varying"),
    factor_mean = c(NA, "class-varying (c1 = 0)", "class-varying (c1 = 0)",
                    "fixed 0", "fixed 0", "fixed 0"),
    factor_variance = c(NA, "fixed 1", "class-varying (c1 = 1)", "fixed 1",
                        "fixed 1", "fixed 1"),
    residuals = c("varying or equal", "invariant", "invariant", "invariant",
                  "varying or equal", "varying or equal"),
    stringsAsFactors = FALSE
  )
}

# Internal: expand a preset name + residuals choice into a constraint plan.
preset_plan <- function(model, residuals = c("varying", "equal")) {
  model <- match.arg(model, c("fma", "fmm1", "fmm2", "fmm3", "fmm4", "lpa"))
  residuals <- match.arg(residuals)
  respects_residuals <- model %in% c("lpa", "fma", "fmm4")
  list(
    model = model,
    residuals = if (respects_residuals) residuals else "equal",
    factor = model != "lpa",
    lambda_varying = model == "fmm4",
    nu_varying = model %in% c("lpa", "fmm3", "fmm4", "fma"),
    # alpha free in classes >= 2 (class 1 fixed 0) for fmm1/fmm2, else fixed 0
    alpha_varying = model %in% c("fmm1", "fmm2"),
    # psi free in classes >= 2 (class 1 fixed 1) for fmm2, else fixed 1
    psi_varying = model == "fmm2",
    theta_varying = respects_residuals && residuals == "varying"
  )
}

# Internal: expected free-parameter count, used by print methods and tests.
npar_expected <- function(model, residuals, J, K) {
  plan <- preset_plan(model, residuals)
  n <- 0L
  if (plan$factor) {
    n <- n + if (plan$lambda_varying) K * J else J
    if (plan$alpha_varying) n <- n + (K - 1L)
    if (plan$psi_varying) n <- n + (K - 1L)
  }
  n <- n + if (plan$nu_varying) K * J else J
  n <- n + if (plan$theta_varying) K * J else J
  n + (K - 1L)
}
