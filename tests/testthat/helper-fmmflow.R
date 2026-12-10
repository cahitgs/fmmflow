# Gold-standard reference values transcribed from the Mplus outputs that
# accompany the shipped fmm_demo.dat (see the fmmflow development notes):
#   FMA:  .../FMM/fmm_demo_FMM.out  (3-class factor mixture, MLR, STARTS 120 30)
#   LPA:  .../FMM/fmm_demo_LPA.out  (3-class LPA, class-varying variances)
# ML and MLR share loglikelihood and point estimates, so LL/IC/parameter
# comparisons are valid. The Mplus standard errors are MLR (sandwich) ones
# and are compared with fmmflow's robust standard errors, not with its
# maximum-likelihood ones.
mplus_ref <- list(
  fma_k3 = list(
    ll = -4933.760, npar = 44,
    aic = 9955.520, bic = 10155.768, abic = 10016.059,
    entropy = 0.997,
    loadings = c(0.833, 0.872, 0.694, 0.761, 0.817, 0.686),
    props_sorted = c(0.314, 0.343, 0.343),
    # MLR: Est./S.E. of the six loadings and the H0 scaling correction factor
    loadings_z_mlr = c(28.702, 27.499, 26.042, 26.148, 29.631, 24.485),
    scaling = 0.9861,
    intercepts_sorted = rbind(
      c(2.322, 2.090, 3.292, 4.276, 5.429, 5.660),
      c(3.782, 3.904, 3.827, 3.983, 3.855, 3.958),
      c(5.429, 5.130, 3.951, 2.927, 2.194, 2.019))
  ),
  lpa_k3 = list(
    ll = -6325.374, npar = 38,
    aic = 12726.748, bic = 12899.689, abic = 12779.031,
    scaling = 1.0703
  )
)

read_fmm_demo <- function() {
  path <- system.file("extdata", "fmm_demo.dat", package = "fmmflow")
  if (!nzchar(path)) {
    path <- file.path(testthat::test_path(), "..", "..", "inst", "extdata",
                      "fmm_demo.dat")
  }
  read.table(path, col.names = c("id", paste0("y", 1:6), "trueclass"))
}

tiny_starts <- function(seed = 1) fmm_starts(n_initial = 4L, n_final = 2L,
                                             seed = seed)

skip_if_no_openmx <- function() {
  testthat::skip_if_not_installed("OpenMx")
}

small_sim <- function(n = 250L) fmm_sim[seq_len(n), ]
