# Monte Carlo study 2: the bootstrapped likelihood ratio test.
#
# How often does blrt() reject when the smaller model is true (type I error),
# how often when it is false (power), and how often are the bootstrap fits
# not replicated? Judged against the generating number of classes, not
# against other software.
#
# Three cells. In each replication a data set is generated with K classes,
# the model is fitted for K - 1, K, and K + 1 classes, and two tests are run:
# K + 1 against K (the smaller model is true) and K against K - 1 (it is
# false).
#   two       K = 2, proportions .6/.4, N = 500; FMA with equal residual
#             variances
#   three     K = 3, proportions .55/.30/.15, N = 800 (the moderate benchmark
#             population); FMA with equal residual variances
#   varying   the population of "two", analyzed with class-specific residual
#             variances, where the likelihood of the larger model is unbounded
#
# To keep the cost down the bootstrap draws come in batches of 20 and stop as
# soon as the decision at the .05 level cannot change: with 100 draws the
# test rejects if and only if fewer than 5 bootstrap statistics reach the
# observed one, so drawing stops at the fifth. The test of K against K - 1
# uses 40 draws (it rejects if at most one statistic reaches the observed).
# With p = (1 + number reaching the observed) / (draws + 1), stopping at the
# fifth (second) is exact: the p-value is then above .05 whatever the
# remaining draws give. The decision itself is taken from the p-value of
# the draws that were completed, so a failed draw does not distort it.
#
# The bootstrap fits use the default budget of blrt() (40 initial and 8
# final-stage random starts, one refit with doubled starts).
#
# Two decisions are recorded for every test: the one from the p-value, and
# the one from the sensitivity value p_upper, in which every draw whose
# larger model was not replicated has its statistic raised by the largest
# change that a refit produced in any draw of the test (see ?blrt).
#
# Usage, from the repository root:
#   Rscript simulation/20_blrt.R [repo = "."] [workers = 8] [reps = 200] [cells = all]
#                                [tag = ""] [out = <repo>/simulation/results]
# `tag` is appended to the names of the output files, so that a run of some
# cells does not overwrite the results of the others; `out` is the folder the
# output is written to. Set FMMFLOW_DEV=1 to run against the source tree.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 8L
reps <- if (length(args) >= 3L) as.integer(args[[3L]]) else 200L
only <- if (length(args) >= 4L && args[[4L]] != "all") strsplit(args[[4L]], ",")[[1L]] else NULL
tag <- if (length(args) >= 5L) args[[5L]] else ""
dev <- nzchar(Sys.getenv("FMMFLOW_DEV"))

tutorial_nu <- rbind(c(5.5, 5.2, 4.0, 3.0, 2.2, 2.0),
                     c(3.7, 3.9, 3.8, 4.0, 3.8, 3.9),
                     c(2.2, 2.0, 3.2, 4.2, 5.4, 5.6))
shrink <- function(nu, by) {
  centre <- colMeans(nu)
  sweep(sweep(nu, 2, centre) * by, 2, centre, "+")
}
two <- list(n = 500, props = c(0.6, 0.4), intercepts = shrink(tutorial_nu, 0.35)[c(1, 3), ])
cells <- list(
  two = list(pop = two, K = 2L, residuals = "equal"),
  three = list(pop = list(n = 800, props = c(0.55, 0.30, 0.15),
                          intercepts = shrink(tutorial_nu, 0.35)),
               K = 3L, residuals = "equal"),
  varying = list(pop = two, K = 2L, residuals = "varying")
)
# Seeds belong to the population: "two" and "varying" analyze the same data
# sets, and a run of some cells uses the same seeds as a run of all.
seed_base <- c(two = 2000000L, three = 4000000L, varying = 2000000L)
if (!is.null(only)) cells <- cells[names(cells) %in% only]
stopifnot(length(cells) > 0L)

one_rep <- function(task, cells) {
  cell <- cells[[task$cell]]
  ind <- paste0("y", 1:6)
  d <- do.call(simulate_fmm, c(cell$pop, list(seed = task$seed)))
  K <- cell$K
  t0 <- proc.time()[[3L]]
  run <- tryCatch(
    fit_fmm(d, ind, classes = (K - 1L):(K + 1L), model = "fma",
            residuals = cell$residuals, starts = fmm_starts(100L, 10L, seed = task$seed),
            verbose = FALSE, hessian = FALSE),
    error = function(e) conditionMessage(e))
  if (is.character(run) || length(run$fits) < 3L) {
    return(data.frame(cell = task$cell, rep = task$rep, seed = task$seed,
                      error = if (is.character(run)) run else "a model failed",
                      stringsAsFactors = FALSE))
  }
  flag <- function(k, what) isTRUE(run$fits[[paste0("k", k)]]$status[[what]])
  # One test in batches; stop when the decision at .05 is settled.
  sequential <- function(k, batches, reject_below) {
    draws <- NULL
    for (b in seq_len(batches)) {
      res <- suppressWarnings(blrt(run, k = k, n_boot = 20L, seed = task$seed + 1000L * b,
                                   verbose = FALSE))
      draws <- rbind(draws, attr(res, "draws"))
      if (sum(draws$T >= res$T, na.rm = TRUE) >= reject_below) break
    }
    used <- is.finite(draws$T)
    exceed <- used & draws$T >= res$T
    # Drawing stopped early only because the test can no longer reject. If
    # all batches were drawn, the decision is taken from the p-value itself,
    # so that it stays exact when a draw has failed and fewer than the
    # planned number are available.
    complete <- sum(exceed) < reject_below
    gain <- max(c(0, draws$gain0[used], draws$gain1[used]))
    exceed_upper <- used & (draws$T + ifelse(draws$replicated1, 0, gain) >= res$T)
    p <- (1 + sum(exceed)) / (sum(used) + 1)
    p_upper <- (1 + sum(exceed_upper)) / (sum(used) + 1)
    data.frame(T = res$T, draws = sum(used), failed_draws = sum(!used), exceed = sum(exceed),
               p = p, reject = complete && p <= 0.05,
               reject_upper = complete && p_upper <= 0.05,
               nonreplicated = sum(used & !draws$replicated),
               inadmissible = sum(used & !draws$admissible1),
               refitted = sum(draws$refits > 0L, na.rm = TRUE),
               gain_max = gain,
               T_boot_max = max(draws$T[used]),
               observed_replicated = flag(k, "replicated") && flag(k - 1L, "replicated"),
               observed_admissible = flag(k, "admissible") && flag(k - 1L, "admissible"))
  }
  null_true <- sequential(K + 1L, batches = 5L, reject_below = 5L)
  null_false <- sequential(K, batches = 2L, reject_below = 2L)
  out <- rbind(cbind(test = "smaller model true", k = K + 1L, null_true),
               cbind(test = "smaller model false", k = K, null_false))
  cbind(cell = task$cell, rep = task$rep, seed = task$seed, out,
        secs = proc.time()[[3L]] - t0, error = NA_character_, stringsAsFactors = FALSE)
}

tasks <- do.call(rbind, lapply(names(cells), function(nm) {
  data.frame(cell = nm, rep = seq_len(reps), seed = seed_base[[nm]] + seq_len(reps),
             stringsAsFactors = FALSE)
}))
# replication by replication across the cells, so that a run that is cut
# short has covered all cells equally
tasks <- tasks[order(tasks$rep, match(tasks$cell, names(cells))), ]
key <- function(d) paste(d$cell, d$rep)

out <- if (length(args) >= 6L) args[[6L]] else file.path(repo, "simulation", "results")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out, winslash = "/")
# The study takes many hours, so every replication is saved to a file of its
# own as soon as it has finished (blrt_parts<tag>/<cell>_<replication>.rds),
# and a run that was interrupted continues from the saved replications (same
# seeds, same results) when the script is called again with the same tag. The
# replications still to do are handed out one at a time to whichever process
# is free. With workers = 0 nothing is computed and the summary of the
# replications saved so far is written, for a look at a run in progress.
# blrt_raw<tag>.rds is written only when every replication is there.
parts_dir <- file.path(out, paste0("blrt_parts", tag))
dir.create(parts_dir, showWarnings = FALSE)
part_name <- function(d) sprintf("%s_%04d.rds", d$cell, d$rep)
saved <- function() {
  # blrt_partial<tag>.rds holds replications that the first version of this
  # script saved in chunks (a named list); it is read so that a run begun
  # with that version can be continued.
  chunked <- file.path(out, paste0("blrt_partial", tag, ".rds"))
  done <- if (file.exists(chunked)) readRDS(chunked) else list()
  done <- done[names(done) %in% key(tasks)]
  rest <- tasks[!(key(tasks) %in% names(done)), ]
  files <- file.path(parts_dir, part_name(rest))
  have <- file.exists(files)
  parts <- lapply(files[have], function(f) tryCatch(readRDS(f), error = function(e) NULL))
  names(parts) <- key(rest)[have]
  c(done, parts[!vapply(parts, is.null, logical(1L))])
}
# Runs one replication in a worker process and saves it before returning it.
# An error that one_rep() does not catch itself is recorded as a failed
# replication, with its message.
run_one <- function(task, cells, one_rep, parts_dir, part_name) {
  t0 <- proc.time()[[3L]]
  res <- tryCatch(one_rep(task, cells), error = function(e) {
    data.frame(cell = task$cell, rep = task$rep, seed = task$seed,
               error = conditionMessage(e), stringsAsFactors = FALSE)
  })
  file <- file.path(parts_dir, part_name(task))
  saveRDS(res, paste0(file, ".tmp"))
  if (file.exists(file)) unlink(file)
  file.rename(paste0(file, ".tmp"), file)
  cat(sprintf("[%s] %s %d: %.1f min%s\n", format(Sys.time(), "%Y-%m-%d %H:%M"), task$cell,
              task$rep, (proc.time()[[3L]] - t0) / 60,
              if (all(is.na(res$error))) "" else " (failed)"),
      file = file.path(parts_dir, "progress.log"), append = TRUE)
  res
}

summarise <- function(d, subset_label) {
  p <- mean(d$reject)
  pu <- mean(d$reject_upper)
  data.frame(cell = d$cell[1L], test = d$test[1L], k = d$k[1L], subset = subset_label,
             replications = nrow(d),
             rejection_rate = p, mc_se = sqrt(p * (1 - p) / nrow(d)),
             rejection_rate_upper = pu,
             mean_draws = mean(d$draws),
             share_draws_nonreplicated = sum(d$nonreplicated) / sum(d$draws),
             share_draws_inadmissible = sum(d$inadmissible) / sum(d$draws),
             median_T = stats::median(d$T), mean_minutes = mean(d$secs) / 60,
             stringsAsFactors = FALSE)
}
# One table from the replications finished so far, and its summary.
collect <- function(parts) {
  # replications that failed carry fewer columns; fill them before binding
  cols <- unique(unlist(lapply(parts, names)))
  res <- do.call(rbind, lapply(parts, function(x) {
    for (nm in setdiff(cols, names(x))) x[[nm]] <- NA
    x[cols]
  }))
  rownames(res) <- NULL
  ok <- res[!is.na(res$test), ]
  summ <- do.call(rbind, lapply(split(ok, list(ok$cell, ok$test), drop = TRUE), function(d) {
    proper <- d[d$observed_replicated & d$observed_admissible, ]
    rbind(summarise(d, "all replications"),
          if (nrow(proper)) summarise(proper, "observed solutions replicated and admissible"))
  }))
  summ <- summ[order(match(summ$cell, names(cells)), summ$k, summ$subset), ]
  rownames(summ) <- NULL
  list(results = res, summary = summ)
}

done <- saved()
todo <- tasks[!(key(tasks) %in% names(done)), ]
if (length(done)) cat(length(done), "of", nrow(tasks), "replications are already saved\n")
raw_file <- file.path(out, paste0("blrt_raw", tag, ".rds"))
version <- NA_character_
t0 <- proc.time()[[3L]]
if (nrow(todo) && workers > 0L) {
  cl <- parallel::makeCluster(workers)
  parallel::clusterExport(cl, c("dev", "repo"))
  invisible(parallel::clusterEvalQ(cl, {
    suppressPackageStartupMessages(library(OpenMx))
    if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
    NULL
  }))
  version <- parallel::clusterEvalQ(cl, as.character(utils::packageVersion("fmmflow")))[[1L]]
  cat(sprintf("[%s] fmmflow %s: %d replications to run on %d processes\n",
              format(Sys.time(), "%Y-%m-%d %H:%M"), version, nrow(todo), workers))
  invisible(parallel::clusterApplyLB(cl, split(todo, seq_len(nrow(todo))), run_one,
                                     cells = cells, one_rep = one_rep, parts_dir = parts_dir,
                                     part_name = part_name))
  parallel::stopCluster(cl)
  done <- saved()
}
mins <- (proc.time()[[3L]] - t0) / 60

have <- intersect(key(tasks), names(done))
if (length(have)) {
  utils::write.csv(collect(done[have])$summary,
                   file.path(out, paste0("blrt_summary", tag, ".csv")), row.names = FALSE)
}
if (length(have) < nrow(tasks)) {
  cat(sprintf("%d of %d replications are saved; blrt_raw%s.rds is written when all of them are\n",
              length(have), nrow(tasks), tag))
} else {
  if (is.na(version) && file.exists(raw_file)) {
    # nothing was left to run: keep what the run that finished has recorded
    old <- readRDS(raw_file)
    version <- old$version
    mins <- old$minutes
  }
  final <- collect(done[key(tasks)])
  res <- final$results
  summ <- final$summary
  saveRDS(list(results = res, cells = cells, reps = reps, version = version, minutes = mins),
          raw_file)
  options(width = 250)
  cat(sprintf("fmmflow %s | %d replications per cell | %d processes | %.1f min in this run | failed replications: %d\n\n",
              version, reps, workers, mins, sum(is.na(res$test))))
  print(summ, row.names = FALSE, digits = 3)
}
