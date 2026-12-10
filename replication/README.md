# Replication of the tutorial article

The scripts in this folder produce every table, figure, and number of the
two worked examples of the tutorial article. Run them from the root of the
repository:

```
Rscript replication/01_tutorial.R  [repo = "."] [cores = 4] [n_boot = 99]
Rscript replication/02_example2.R  [repo = "."] [cores = 4] [n_boot = 99]
```

They use the installed package; set the environment variable `FMMFLOW_DEV=1`
to run against the source tree instead. `cores` is the number of processes
for the bootstrapped likelihood ratio tests; the results do not depend on it.

| Script | Data | Output (`replication/output/`) |
|---|---|---|
| `01_tutorial.R` | `fmm_sim` | `ex1_population.csv`, `ex1_enumeration.csv`, `ex1_budgets.csv`, `ex1_alternatives.csv`, `ex1_observed_check.csv`, `ex1_retained.txt`, `ex1_classification.txt`, `ex1_blrt*.csv` and `.txt`, `ex1_profiles.png`, `ex1_values.csv`, `ex1_session.txt` |
| `02_example2.R` | `fmm_sim2` | `ex2_population.txt`, `ex2_enumeration.csv`, `ex2_alternatives.csv`, `ex2_retained.txt`, `ex2_classification.txt`, `ex2_D.txt`, `ex2_distal.csv`, `ex2_covariate.csv`, `ex2_blrt*.csv` and `.txt`, `ex2_profiles.png`, `ex2_values.csv`, `ex2_session.txt` |

`ex1_session.txt` records the software versions and the processor, and both
`*_session.txt` files record the run times. The `*_blrt_draws.csv` files hold one row per bootstrap draw:
its seed, both loglikelihoods, how many random final-stage starts reached
each, the statistic, what the refits gained, and whether the solutions were
proper. The `*_larger*` files repeat the test of one class more than the
retained model with a larger bootstrap budget (100 initial and 20 final
starts). The `*_values.csv` files hold the numbers that the text of the
article cites and that are in no other table (class sizes, shares, run
times), and the `.txt` files the printed results that the article quotes;
the manuscript reads both when it is built.

The other results of the article come from two more folders:

* [`validation/`](../validation/): the benchmark against Mplus.
* [`simulation/`](../simulation/): the Monte Carlo studies.

## Run times

On a laptop with an 8-core processor, `01_tutorial.R` takes about 55
minutes and `02_example2.R` about 35 minutes, both with six processes for
the bootstrap tests, which take most of the time (see the `*_session.txt`
files).
