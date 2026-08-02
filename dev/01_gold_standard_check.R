# Full gold-standard reproduction of the Mplus reference outputs on
# inst/extdata/fmm_demo.dat. The fast CI versions of these checks live in
# tests/testthat/test-fit-*-gold.R; this script runs them with generous
# starts and prints a side-by-side comparison.
#
# Mplus references:
#   FMA k=3: LL = -4933.760, npar = 44, entropy = .997,
#            loadings = .833 .872 .694 .761 .817 .686   (fmm_demo_FMM.out)
#   LPA k=3: LL = -6325.374, npar = 38                  (fmm_demo_LPA.out)
#            (competing local optimum at LL = -6329.178)

devtools::load_all(".")
dat <- read.table(file.path("inst", "extdata", "fmm_demo.dat"),
                  col.names = c("id", paste0("y", 1:6), "trueclass"))
ind <- paste0("y", 1:6)

cat("=== FMA k = 3 ===\n")
fma <- fit_fmm_single(dat, ind, k = 3, model = "fma",
                      starts = fmm_starts(24, 6, seed = 1), verbose = TRUE)
cat(sprintf("LL %.4f (Mplus -4933.760) | npar %d | entropy %.3f | reps %d\n",
            fma$loglik, fma$npar, fma$indices["entropy"],
            fma$best_ll_replications))

cat("\n=== LPA k = 3 (hard surface; needs the full start rotation) ===\n")
lpa <- fit_fmm_single(dat, ind, k = 3, model = "lpa",
                      starts = fmm_starts(48, 12, seed = 2), verbose = TRUE)
cat(sprintf("LL %.4f (Mplus -6325.374) | npar %d | reps %d\n",
            lpa$loglik, lpa$npar, lpa$best_ll_replications))

cat("\nCross-classification (FMA, true vs assigned):\n")
print(table(true = dat$trueclass, assigned = fma$assignment))
