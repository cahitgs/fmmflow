# fmmflow

A complete **factor mixture model (FMM) workflow** on top of
[OpenMx](https://openmx.ssri.psu.edu/): data checking, model
specification through presets (`lpa`, `fmm1`-`fmm4`, `fma`), Mplus-style
multiple random starts, class enumeration, information criteria and
classification diagnostics, a bootstrapped likelihood ratio test,
posterior classification, ggplot2 visualizations, and a point-and-click
Shiny interface (`run_fmm_app()`).

Benchmarked against Mplus: the focal three-class factor mixture and
three-class LPA reproduce the Mplus solutions on the shipped demo data
to numerical precision (loglikelihood difference 1e-4; loadings
identical to three decimals). The benchmark covers these focal models,
not yet the full preset family.

## Installation

fmmflow needs OpenMx. As of 2026-08-02 the current CRAN Windows binaries
of OpenMx 2.22.11 and RcppParallel 6.2.0 are mutually incompatible
(OpenMx.dll imports the TBB symbol `tbb::detail::r1::observe` which the
new RcppParallel.dll no longer exports). Until CRAN rebuilds OpenMx,
install the last known-good pair from the dated Posit snapshot:

```r
install.packages(c("RcppParallel", "OpenMx"),
                 repos = "https://packagemanager.posit.co/cran/2026-07-20",
                 type = "win.binary")
```

Do **not** let `update.packages()` upgrade RcppParallel past this pin
until CRAN's OpenMx has been rebuilt against RcppParallel >= 6.2.0.

Then install fmmflow from GitHub:

```r
remotes::install_github("cahitgs/fmmflow")
```

## Quick start

```r
library(fmmflow)

ind <- paste0("y", 1:6)
check_fmm_data(fmm_sim, ind)

run <- fit_fmm(fmm_sim, ind, classes = 1:4, model = "fma",
               starts = fmm_starts(24, 6, seed = 1))
summary(run)
plot(run, type = "ic")
plot(run, type = "profiles", k = 3)

best <- run$fits$k3
summary(best)
head(fmm_augment(best))

blrt(run, n_boot = 99, seed = 1)   # expensive; see ?blrt
```

See the vignette for the full worked analysis:
`vignette("fmmflow-workflow")`.

## Model presets

| Preset | Loadings | Intercepts | Factor mean | Factor variance | Residuals |
|--------|----------|------------|-------------|-----------------|-----------|
| `lpa`  | (no factor) | class-varying | - | - | varying/equal |
| `fmm1` | invariant | invariant | class-varying (c1 = 0) | fixed 1 | invariant |
| `fmm2` | invariant | invariant | class-varying (c1 = 0) | class-varying (c1 = 1) | invariant |
| `fmm3` | invariant | class-varying | fixed 0 | fixed 1 | invariant |
| `fmm4` | class-varying | class-varying | fixed 0 | fixed 1 | varying/equal |
| `fma`  | invariant | class-varying | fixed 0 | fixed 1 | varying/equal |

`fma` is the Morin-style factor mixture analysis specification
(equivalent to Mplus `G BY y1* ...; G@1; [G@0];` with class-specific
intercepts and residual variances). `fma` with `residuals = "equal"`
equals `fmm3`.

## Roadmap

* Covariates/distal outcomes (three-step / BCH corrections).
* Multiple-group (KNOWNCLASS-style) profile similarity analysis.
