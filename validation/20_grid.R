# Benchmark grid, part 1: fit every preset (eight specifications once the
# residual-variance option is counted) for k = 1..4 under six data
# conditions, in Mplus and in fmmflow, and save everything needed for the
# comparison (21_grid_report.R).
#
# Usage, from the repository root (after 01_generate_data.R):
#   Rscript validation/20_grid.R [repo = "."] [workers = 8] [package dir = repo]
#                                [n_initial = 200] [n_final = 20] [conditions = all]
#                                [reuse = yes]
# With reuse = yes an Mplus model whose output file already exists is not run
# again; delete validation/mplus-9.1.1/ to rerun everything.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 8L
pkg_dir <- normalizePath(if (length(args) >= 3L) args[[3L]] else repo, winslash = "/")
n_initial <- if (length(args) >= 4L) as.integer(args[[4L]]) else 200L
n_final <- if (length(args) >= 5L) as.integer(args[[5L]]) else 20L
only <- if (length(args) >= 6L && args[[6L]] != "all") strsplit(args[[6L]], ",")[[1L]] else NULL
reuse <- !(length(args) >= 7L && args[[7L]] %in% c("no", "false", "FALSE"))

helpers <- file.path(repo, "validation", "R", c("mplus_syntax.R", "mplus_run.R"))
for (h in helpers) source(h)

y <- paste0("y", 1:6)
conditions <- data.frame(
  condition = c("easy", "moderate", "missing", "varying", "nonnormal", "factor"),
  file = c(file.path(repo, "inst", "extdata", "fmm_demo.dat"),
           file.path(repo, "validation", "data",
                     paste0(c("moderate", "missing", "varying", "nonnormal", "factor"), ".dat"))),
  stringsAsFactors = FALSE)
if (!is.null(only)) conditions <- conditions[conditions$condition %in% only, ]
stopifnot(nrow(conditions) > 0L, all(file.exists(conditions$file)))

specs <- data.frame(
  model = c("lpa", "lpa", "fmm1", "fmm2", "fmm3", "fmm4", "fmm4", "fma"),
  residuals = c("varying", "equal", "equal", "equal", "equal", "varying",
                "equal", "varying"),
  stringsAsFactors = FALSE)
classes <- 1:4
col_names <- c("id", y, "tclass")

work_root <- file.path(repo, "validation", "mplus-9.1.1")
for (i in seq_len(nrow(conditions))) {
  dir.create(file.path(work_root, conditions$condition[i]), recursive = TRUE,
             showWarnings = FALSE)
  file.copy(conditions$file[i],
            file.path(work_root, conditions$condition[i], "data.dat"), overwrite = TRUE)
}

mplus_tasks <- merge(merge(merge(conditions["condition"], specs),
                           data.frame(k = classes)),
                     data.frame(estimator = c("MLR", "ML"), stringsAsFactors = FALSE))
mplus_tasks$name <- sprintf("%s_%s_k%d_%s", mplus_tasks$model,
                            substr(mplus_tasks$residuals, 1L, 3L), mplus_tasks$k,
                            tolower(mplus_tasks$estimator))
mplus_tasks <- mplus_tasks[order(-mplus_tasks$k), ]
rownames(mplus_tasks) <- NULL

mplus_one <- function(i, tasks, work_root, col_names, y, reuse) {
  sp <- preset_spec(tasks$model[i], tasks$residuals[i])
  dir <- file.path(work_root, tasks$condition[i], tasks$name[i])
  out <- file.path(dir, paste0(tasks$name[i], ".out"))
  t0 <- proc.time()[[3L]]
  ran <- FALSE
  if (!(reuse && file.exists(out))) {
    inp <- mplus_input(sp, tasks$k[i], data_file = "../data.dat", names = col_names,
                       y = y, idvar = "id", missing = "ALL (-999)",
                       estimator = tasks$estimator[i], processors = 2L,
                       savedata = if (tasks$estimator[i] == "MLR" && tasks$k[i] > 1L) "cprob.dat")
    out <- run_mplus(inp, dir, tasks$name[i])
    ran <- TRUE
  }
  res <- parse_mplus_out(out)
  res$out <- out
  res$cprob <- file.path(dir, "cprob.dat")
  res$secs <- if (ran) proc.time()[[3L]] - t0 else NA_real_
  res
}

fmmflow_tasks <- merge(conditions, specs)
# One specification, all class counts in one run, as a user would fit them.
fmmflow_one <- function(i, tasks, classes, n_initial, n_final, col_names, y) {
  d <- utils::read.table(tasks$file[i], col.names = col_names, na.strings = "-999")
  run <- fit_fmm(d, y, classes = classes, model = tasks$model[i],
                 residuals = tasks$residuals[i],
                 starts = fmm_starts(n_initial, n_final, seed = 1L), verbose = FALSE)
  lapply(run$fits, function(f) {
    list(condition = tasks$condition[i], model = tasks$model[i],
         residuals = tasks$residuals[i], k = f$k, ll = f$loglik, npar = f$npar,
         reps = f$best_ll_replications, converged = f$status$converged,
         replicated = f$status$replicated, admissible = f$status$admissible,
         note = f$status$note, entropy = unname(f$indices["entropy"]),
         weights = f$weights, mu = f$mu, sigma = f$sigma, estimates = f$estimates,
         vcov = f$vcov, n = f$n,
         posterior = f$posterior, reference_class = match(1L, f$class_order),
         logit_reference = match(f$k, f$class_order),
         scaling = f$scaling, condition_number = f$diagnostics$condition_number,
         gradient_max = f$diagnostics$gradient_max, ll_gain = f$diagnostics$ll_gain,
         scores_pd = f$diagnostics$scores_pd, engine = f$control$engine,
         secs = unname(run$timing[paste0("k", f$k)]))
  })
}

cl <- parallel::makeCluster(workers)
on.exit(parallel::stopCluster(cl), add = TRUE)
parallel::clusterExport(cl, c("helpers", "pkg_dir"))
invisible(parallel::clusterEvalQ(cl, {
  for (h in helpers) source(h)
  suppressPackageStartupMessages(library(OpenMx))
  pkgload::load_all(pkg_dir, quiet = TRUE)
  NULL
}))

t0 <- proc.time()[[3L]]
mp <- parallel::clusterApplyLB(cl, seq_len(nrow(mplus_tasks)), mplus_one,
                               tasks = mplus_tasks, work_root = work_root,
                               col_names = col_names, y = y, reuse = reuse)
mplus_minutes <- (proc.time()[[3L]] - t0) / 60
n_ran <- sum(!is.na(vapply(mp, `[[`, numeric(1), "secs")))
cat(sprintf("Mplus: %d models, %d run now and %d read from existing output, %.1f min\n",
            nrow(mplus_tasks), n_ran, nrow(mplus_tasks) - n_ran, mplus_minutes))
t0 <- proc.time()[[3L]]
fm_runs <- parallel::clusterApplyLB(cl, seq_len(nrow(fmmflow_tasks)), fmmflow_one,
                                    tasks = fmmflow_tasks, classes = classes,
                                    n_initial = n_initial, n_final = n_final,
                                    col_names = col_names, y = y)
fmmflow_minutes <- (proc.time()[[3L]] - t0) / 60
cat(sprintf("fmmflow: %d models in %.1f min (%d/%d starts, %d processes)\n",
            nrow(fmmflow_tasks) * length(classes), fmmflow_minutes, n_initial, n_final,
            workers))
fmmflow_version <- parallel::clusterEvalQ(
  cl, as.character(utils::packageVersion("fmmflow")))[[1L]]

# The paths of the data files and of the Mplus outputs are saved relative to
# the root of the repository, so that 21_grid_report.R can be run from a copy
# of the repository anywhere.
relative_to_repo <- function(p) {
  inside <- !is.na(p) & startsWith(p, paste0(repo, "/"))
  p[inside] <- substring(p[inside], nchar(repo) + 2L)
  p
}
conditions$file <- relative_to_repo(conditions$file)
mp <- lapply(mp, function(m) {
  for (what in intersect(c("out", "cprob"), names(m))) m[[what]] <- relative_to_repo(m[[what]])
  m
})

dir.create(file.path(repo, "validation", "results"), showWarnings = FALSE)
saveRDS(list(mplus = mp, mplus_tasks = mplus_tasks, fmmflow = fm_runs,
             conditions = conditions, specs = specs, classes = classes, y = y,
             col_names = col_names, fmmflow_version = fmmflow_version,
             starts = c(n_initial, n_final), workers = workers,
             mplus_minutes = mplus_minutes, fmmflow_minutes = fmmflow_minutes,
             date = format(Sys.time(), "%Y-%m-%d %H:%M")),
        file.path(repo, "validation", "results", "grid_raw.rds"))
cat("Saved validation/results/grid_raw.rds; run validation/21_grid_report.R next.\n")
