# fmmflow

A **factor mixture model (FMM) workflow** for R: data checking, model
specification through presets (`lpa`, `fmm1`-`fmm4`, `fma`), a replicated
multistart search, class enumeration with information criteria and
classification diagnostics, maximum-likelihood and robust standard
errors, a bootstrapped likelihood ratio test that records every bootstrap
fit, the inputs of classification-error-corrected analyses (three-step,
BCH), ggplot2 visualizations, and a point-and-click Shiny interface
(`run_fmm_app()`). Final estimates come from
[OpenMx](https://openmx.ssri.psu.edu/).

Every fitted model reports three things separately: whether the final
optimizer pass **converged** (its status, checked against the analytic
gradient), whether the best loglikelihood was **replicated** by at least
three random final-stage starts, and whether the solution is
**admissible** (no variance at a bound, no empty class, a
positive-definite information matrix). All three together are a necessary
condition for interpreting a model, not a sufficient one.

## Validation

* **Against Mplus 9.1.1**: all presets (eight specifications), one to
  four classes, six data sets (well-separated and overlapping classes,
  unequal class sizes, missing data, class-specific measurement
  parameters, skewed within-class distributions, classes that differ only
  in the factor). These are 192 model fits and 156 distinct models. For
  117 of them both programs report a replicated and proper solution, and
  in all 117 they report the same solution at the precision Mplus prints:
  loglikelihood to three decimals, parameter estimates, both kinds of
  standard errors, and casewise posterior probabilities. Wherever Mplus
  reports a replicated and proper solution for a mixture (112 models),
  fmmflow reaches the same loglikelihood (111) or a higher one at a
  boundary solution that it flags as inadmissible (1). The other 39
  models are overextracted or otherwise improper in at least one program;
  each is listed with the reason. `fmm2` could be compared for two classes
  only: with three or four classes Mplus returns no proper solution in
  any data set. The likelihood ratio test is compared with Mplus TECH14,
  and BCH and three-step analyses computed from fmmflow's exports with the
  Mplus `AUXILIARY` options. Scripts, Mplus inputs and outputs, and
  results: [`validation/`](validation/).
* **Against the truth**, in Monte Carlo studies of parameter recovery,
  of the two standard errors, and of the likelihood ratio test:
  [`simulation/`](simulation/).
* The scripts that produce every table and figure of the tutorial
  article: [`replication/`](replication/).

## Installation

fmmflow needs OpenMx, which installs from CRAN, and is itself installed
from GitHub. It contains no compiled code, so no build tools are needed:

```r
install.packages("OpenMx")
remotes::install_github("cahitgs/fmmflow")
```

If `library(OpenMx)` fails on Windows with "The specified procedure could
not be found", update OpenMx and RcppParallel: binaries of the two that
were built at different times can be incompatible.

## Quick start

```r
library(fmmflow)

ind <- paste0("y", 1:6)
check_fmm_data(fmm_sim, ind)

st  <- fmm_starts(n_initial = 200, n_final = 20, seed = 1)
lpa <- fit_fmm(fmm_sim, ind, classes = 1:6, model = "lpa", starts = st)
fma <- fit_fmm(fmm_sim, ind, classes = 1:6, model = "fma", starts = st)
fit_table(list(lpa, fma))        # criteria, class sizes, and the three flags

best <- fma$fits$k3
best                             # converged / replicated / admissible
summary(best)                    # diagnostics; estimates with both standard errors
plot(best)                       # profile plot
shape_level(best)                # how much of the class differences is level
classification_error(best)$D     # input of three-step and BCH analyses

# k against k - 1 for k = 2, 3, 4, with equal residual variances
fmm3 <- fit_fmm(fmm_sim, ind, classes = 1:4, model = "fmm3", starts = st)
blrt(fmm3, n_boot = 99, seed = 1, cores = 4)    # see ?blrt
```

See the vignette for the worked analysis, `vignette("fmmflow-workflow")`,
and `?fmm_sim2` for a harder data set with a covariate and a distal
outcome.

## Model presets

| Preset | Loadings | Intercepts | Factor mean | Factor variance | Residual variances |
|--------|----------|------------|-------------|-----------------|--------------------|
| `lpa`  | (no factor) | class-specific | - | - | class-specific or equal |
| `fmm1` | invariant | invariant | 0 in one class, free in the others | 1 | invariant |
| `fmm2` | invariant | invariant | 0 in one class, free in the others | 1 in one class, free in the others | invariant |
| `fmm3` | invariant | class-specific | 0 | 1 | invariant |
| `fmm4` | class-specific | class-specific | 0 | 1 | class-specific or equal |
| `fma`  | invariant | class-specific | 0 | 1 | class-specific or equal |

`fma` is the Morin-style factor mixture analysis specification
(equivalent to Mplus `G BY y1* ...; G@1; [G@0];` with class-specific
intercepts and residual variances). `fma` with `residuals = "equal"`
equals `fmm3`. The sign of the factor is fixed after estimation: loadings
are reported so that they sum to a positive number.

With class-specific residual variances the likelihood of a mixture is
unbounded, so residual variances are bounded away from zero. When a model
has more classes than the data support, the search tends to end at that
bound instead of at a proper solution. Such a solution is flagged as not
admissible; do not compare its loglikelihood with others. If equal
residual variances are tenable, the number of classes can be tested with
that specification instead.
