# Validation against Mplus

Everything needed to repeat the comparison of fmmflow with Mplus: the data,
the scripts that write the Mplus inputs and run them, the Mplus outputs, and
the comparison itself. Mplus (9.1.1 was used) must be installed for the
Mplus side; with the outputs in `mplus-9.1.1/` already present, the
comparison can be repeated without it.

Run the scripts from the root of the repository, in this order.

| Script | What it does | Writes |
|---|---|---|
| `01_generate_data.R` | Generates the benchmark data sets (b) to (f) with `simulate_fmm()`; data set (a) is `inst/extdata/fmm_demo.dat` | `data/*.dat`, `data/*_population.rds`, `data/conditions.csv` |
| `20_grid.R` | Fits 192 models (8 specifications x 1 to 4 classes x 6 data sets; 156 distinct models, because with one class the eight specifications are two models) in Mplus and in fmmflow | `mplus-9.1.1/<data set>/`, `results/grid_raw.rds` |
| `21_grid_report.R` | Compares the two programs model by model | `results/grid.csv`, `results/grid_summary.csv`; its printed report is kept in `results/grid_report.log` |
| `22_dump_parsed_outputs.R` | Writes what the benchmark's own reader extracted from every Mplus output | `results/mplus_parsed_scalars.csv`, `results/mplus_parsed_parameters.csv` |
| `23_check_outputs.py` | Reads the same Mplus outputs again with independent code and compares (see below) | prints a report; exit status 0 if everything agrees |
| `24_check_data_identity.R` | Checks that Mplus analyzed the same data values as R (closed-form one-class model) | prints a report |
| `25_larger_budget.R` | Refits, with 1,000/50 starts, every model in which fmmflow ended below a replicated and proper Mplus solution | `results/larger_budget.csv` |
| `26_fmm2_boundary.R` | For `fmm2` models that fmmflow reports as proper where Mplus has a negative factor variance: searches again with starts that have small factor variances | `results/fmm2_boundary.csv` |
| `30_blrt.R` | Bootstrapped likelihood ratio tests: `blrt()` against Mplus TECH14, both with 40 initial and 8 final starts for the larger model in the bootstrap samples (the default of both programs) | `mplus-9.1.1/blrt/`, `results/blrt.csv`, `results/blrt_fmmflow.csv` |
| `31_check_blrt_outputs.py` | Independent reading of the TECH14 outputs; checks them against `results/blrt.csv` and against the loglikelihoods of the grid | prints a report |
| `40_bch_three_step.R` | BCH and three-step results computed from fmmflow's exports against Mplus `AUXILIARY (BCH)` and `(R3STEP)`, on `fmm_sim2` | `mplus-9.1.1/auxiliary/`, `results/bch_three_step.csv`; its printed report is kept in `results/bch_three_step.log` |

`R/mplus_syntax.R` writes the Mplus input of a preset. Every parameter type
is stated explicitly in every class, so that no Mplus default decides what
is held equal across classes. `R/mplus_run.R` runs Mplus and reads its
output; `R/compare.R` matches classes and compares estimates, standard
errors, and posterior probabilities. Where the two programs fix the factor
mean and variance in different classes (`fmm1`, `fmm2`), or use different
reference classes for the class proportions, the fmmflow solution is first
expressed in the parameterization of the Mplus output, with standard errors
by the delta method from fmmflow's covariance matrix of the estimates.

The inputs of the likelihood ratio tests set `LRTSTARTS = 0 0 40 8`
explicitly. That this is also the default of Mplus 9.1.1 is shown by
`mplus-9.1.1/defaults/lrtstarts/`: an input with TECH14 and no `LRTSTARTS`
line, whose output lists the start specifications that Mplus used.

## What counts as agreement

Two solutions are *comparable* when both programs report a solution whose
best loglikelihood is replicated and that is a proper one: in Mplus, no
negative variance and no warning about a non-positive-definite matrix,
about standard errors, or about a parameter fixed to avoid singularity; in
fmmflow, the `converged`, `replicated`, and `admissible` flags. Models that
are not comparable are listed in `results/grid_report.log` with the reason,
together with a cross-tabulation of what each program reports for them.

Because that definition depends on fmmflow's own flags, the report also
gives the comparison without them: for every mixture for which Mplus
reports a replicated and proper solution, whether fmmflow reaches the same
loglikelihood, a lower one, or a higher one.

All counts refer to distinct models. With one class the eight
specifications are two models (a latent profile model and a one-factor
model); `results/grid.csv` marks the rows that repeat one of them
(`distinct = FALSE`).

## Are the Mplus outputs read correctly?

A comparison with Mplus is only as good as the reading of its output files,
so that reading is checked separately.

* `23_check_outputs.py` shares no code with the reader used by the benchmark
  (`R/mplus_run.R`). For every output of the grid it checks that Mplus read
  the right number of observations and that the estimation terminated
  normally or is reported as not having done so; it recomputes AIC, BIC, and
  the sample-size adjusted BIC from the printed loglikelihood, number of
  parameters, and sample size and compares them with the printed criteria;
  and it compares every value the benchmark's reader extracted
  (loglikelihood, number of parameters, scaling correction factor, criteria,
  entropy, class proportions, warnings, and every row of MODEL RESULTS) and
  every Mplus loglikelihood in `results/grid.csv` with its own reading.
* `24_check_data_identity.R` checks that the data are the same: the Mplus
  estimates of the one-class latent profile model must equal the means and
  maximum-likelihood variances computed in R from the data files.
* `31_check_blrt_outputs.py` does the same for the TECH14 runs and checks, as
  the Mplus documentation asks, that the two loglikelihoods of every test are
  those of the corresponding models estimated on their own.

`30_blrt.R` stops if any Mplus run read a wrong number of observations. (An
earlier version copied the data file from inside parallel jobs; one job
could then overwrite the file while another was reading it.)

## Files from the first version of the package

`fmm_demo.inp`, `fmm_demo_FMM.out`, and `fmm_demo_LPA.out` are the Mplus 8.3
input and outputs for the two models that were compared when the package was
first released. The package's tests (`tests/testthat/test-fit-*-gold.R`)
still reproduce them; the reference values are in
`tests/testthat/helper-fmmflow.R`. Mplus 9.1.1 gives the same results for
both models. The data file is `inst/extdata/fmm_demo.dat`; in the three
files its folder on the computer of the run has been removed from the `DATA`
command and from the two places where each output repeats it. Nothing else
in them was changed.
