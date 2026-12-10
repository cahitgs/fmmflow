# Monte Carlo studies

Two studies that check fmmflow against known values instead of against other
software. Run them from the root of the repository; set `FMMFLOW_DEV=1` to
run against the source tree instead of the installed package.

```
Rscript simulation/10_recovery.R [repo = "."] [workers = 8] [reps = 500] [cells = all] [tag = ""]
Rscript simulation/20_blrt.R     [repo = "."] [workers = 8] [reps = 200] [cells = all] [tag = ""]
```

`workers` is the number of processes; every replication has its own seed, so
the results do not depend on it. `cells` selects some of the cells, and
`tag` is appended to the names of the output files so that such a run does
not overwrite the results of the other cells.

## `10_recovery.R`: parameter recovery and standard errors

In every replication a data set is generated, the generating number of
classes is fitted, the classes are matched to the generating ones, and every
estimate is recorded with its maximum-likelihood and its robust standard
error. Eleven cells: six populations, of which the five with class-invariant
residual variances are analyzed both with class-specific residual variances
and with equal ones (cells ending in `_eq`, same data sets).

Every summary is computed for each parameter separately and then summarized
over the parameters of a type (loadings, intercepts, residual variances),
so that biases of opposite sign cannot cancel. Coverage is given for the
replications whose solution is converged, replicated, and admissible, and
for all replications that have standard errors.

Output in `results/`: `recovery_fits*.csv` (replications lost, entropy,
classification accuracy), `recovery_parameters*.csv` (by cell and type of
parameter: mean and largest absolute bias, empirical standard deviation,
ratio of mean standard error to standard deviation, coverage of nominal 95%
intervals, mean and lowest over the parameters), `recovery_by_parameter*.csv`
(the same for every single parameter), `recovery_raw*.rds` (every estimate
of every replication). `Rscript simulation/10_recovery.R <repo> summarize`
recomputes the summaries from the raw file.

## `20_blrt.R`: the bootstrapped likelihood ratio test

In every replication the model is fitted with one class fewer than, as many
as, and one class more than the population, and two tests are run: one in
which the smaller model is true (type I error) and one in which it is false
(power). Three cells; see the header of the script. The bootstrap fits use
the default budget of `blrt()` (40 initial and 8 final starts). The draws
come in batches and stop as soon as the decision at the .05 level is
settled; the decision is taken from the p-value of the completed draws.

Output in `results/`: `blrt_summary*.csv` (rejection rates, share of
bootstrap draws that were not replicated or in which the larger model was
inadmissible), `blrt_raw*.rds` (one row per test).

The study takes many hours, so every replication is saved to a file of its
own when it has finished (`results/blrt_parts<tag>/`). A run that is
interrupted goes on from the saved replications when the same command is
given again, and `blrt_raw*.rds` is written only when all replications are
there. With `workers = 0` nothing is computed and the summary of the
replications saved so far is written. A sixth argument names another folder
for the output.

## Run times

With 500 replications per cell, `10_recovery.R` took 2.6 hours on six
processes, on a machine that was running another job at the same time.

`20_blrt.R` is the expensive one. The reported results come from two calls
on fourteen processes:

```
Rscript simulation/20_blrt.R . 14 200 two,three _eq
Rscript simulation/20_blrt.R . 14 100 varying   _var
```

One replication took 12 minutes on average in the cell `two`, 32 in `three`,
and 23 in `varying`. The first call was interrupted twice and went on from
the saved replications each time; its three parts took 12.7 hours together,
of which the replications that were in progress at an interruption were
computed twice. The second call took 3.1 hours. No replication and no
bootstrap draw failed.
