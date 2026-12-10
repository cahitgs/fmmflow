# Bootstrapped likelihood ratio test: fmmflow's blrt() against Mplus TECH14.
#
# For a set of models from the benchmark grid, k classes are tested against
# k - 1 in both programs, with about the same number of bootstrap draws and
# with the same budget for the k-class model in the bootstrap samples: 40
# initial and 8 final-stage random starts, the default of both programs
# (Mplus: LRTSTARTS = 0 0 40 8). Compared: the loglikelihood of the
# (k - 1)-class model, the observed statistic, and the p-value. For Mplus,
# the number of draws its own warning flags (a smaller statistic than
# observed and an unreplicated k-class loglikelihood) is recorded; for
# fmmflow, the sensitivity values of the p-value and the number of
# unreplicated draws.
#
# The two programs draw different random numbers, so p-values agree only up
# to Monte Carlo error: with B draws and a true p-value p the standard error
# is sqrt(p (1 - p) / B).
#
# Usage, from the repository root (after 01_generate_data.R):
#   Rscript validation/30_blrt.R [repo = "."] [workers = 6] [package dir = repo]
#                                [n_boot = 99] [reuse = yes]
# With reuse = yes, an Mplus output that already exists and was read from the
# right data is not produced again, and the fmmflow results are taken from
# results/blrt_fmmflow.csv if that file exists. Use reuse = no to run
# everything.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 6L
pkg_dir <- normalizePath(if (length(args) >= 3L) args[[3L]] else repo, winslash = "/")
n_boot <- if (length(args) >= 4L) as.integer(args[[4L]]) else 99L
reuse <- !(length(args) >= 5L && args[[5L]] %in% c("no", "false", "FALSE"))

helpers <- file.path(repo, "validation", "R", c("mplus_syntax.R", "mplus_run.R"))
for (h in helpers) source(h)
y <- paste0("y", 1:6)
col_names <- c("id", y, "tclass")
data_file <- function(condition) {
  if (condition == "easy") file.path(repo, "inst", "extdata", "fmm_demo.dat")
  else file.path(repo, "validation", "data", paste0(condition, ".dat"))
}

# Models: the generating structure of each condition with equal residual
# variances (a bounded likelihood), and the tutorial's default, the FMA with
# class-varying residual variances, in the two conditions it is shown for.
families <- rbind(
  data.frame(condition = c("easy", "moderate", "missing", "nonnormal"),
             model = "fmm3", residuals = "equal", stringsAsFactors = FALSE),
  data.frame(condition = c("easy", "moderate"), model = "fma", residuals = "varying",
             stringsAsFactors = FALSE),
  data.frame(condition = "varying", model = "fmm4", residuals = "equal",
             stringsAsFactors = FALSE),
  data.frame(condition = "factor", model = "fmm1", residuals = "equal",
             stringsAsFactors = FALSE))
families$max_k <- ifelse(families$condition == "factor", 3L, 4L)
tests <- do.call(rbind, lapply(seq_len(nrow(families)), function(i) {
  data.frame(families[i, c("condition", "model", "residuals")], k = 2:families$max_k[i],
             family = i, row.names = NULL)
}))

# The data file of a condition is copied once, here, before any Mplus job is
# started. The jobs of one condition run at the same time and read the same
# file; copying it from inside the jobs lets one job overwrite the file while
# another is reading it (which happened in an earlier version of this script:
# Mplus then reported a wrong number of observations). The number of rows is
# kept, and every Mplus output is checked against it below.
work_root <- file.path(repo, "validation", "mplus-9.1.1", "blrt")
expected_n <- vapply(unique(tests$condition), function(cond) {
  dir <- file.path(work_root, cond)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  stopifnot(file.copy(data_file(cond), file.path(dir, "data.dat"), overwrite = TRUE))
  nrow(utils::read.table(data_file(cond), col.names = col_names))
}, integer(1))

observations_read <- function(out) {
  x <- readLines(out, warn = FALSE)
  hit <- grep("Number of observations", x, value = TRUE)
  if (!length(hit)) return(NA_integer_)
  as.integer(sub(".*\\s([0-9]+)\\s*$", "\\1", hit[1L]))
}

mplus_one <- function(i, tests, work_root, col_names, y, n_boot, expected_n, reuse,
                      observations_read) {
  cond <- tests$condition[i]
  dir <- file.path(work_root, cond)
  name <- sprintf("%s_%s_k%d_tech14", tests$model[i], substr(tests$residuals[i], 1L, 3L),
                  tests$k[i])
  out <- file.path(dir, name, paste0(name, ".out"))
  t0 <- proc.time()[[3L]]
  ran <- FALSE
  lrtstarts <- function(file) {
    hit <- grep("LRTSTARTS", readLines(file, warn = FALSE), value = TRUE)
    if (length(hit)) gsub("[[:space:];]+", " ", trimws(hit[1L])) else ""
  }
  if (!(reuse && file.exists(out) && identical(observations_read(out), expected_n[[cond]]) &&
        identical(lrtstarts(out), "LRTSTARTS = 0 0 40 8 "))) {
    sp <- preset_spec(tests$model[i], tests$residuals[i])
    inp <- mplus_input(sp, tests$k[i], data_file = "../data.dat", names = col_names, y = y,
                       idvar = "id", missing = "ALL (-999)", processors = 2L,
                       output = "TECH14")
    # bootstrap settings go into the ANALYSIS command
    at <- grep("^  PROCESSORS", inp)
    inp <- append(inp, c(sprintf("  LRTBOOTSTRAP = %d;", n_boot + 1L),
                         "  LRTSTARTS = 0 0 40 8;", "  K-1STARTS = 400 100;"), after = at)
    out <- run_mplus(inp, file.path(dir, name), name)
    ran <- TRUE
  }
  x <- readLines(out, warn = FALSE)
  flat <- gsub("[[:space:]]+", " ", paste(x, collapse = " "))
  num <- function(pattern) {
    hit <- grep(pattern, x, value = TRUE)
    if (!length(hit)) return(NA_real_)
    as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", hit[length(hit)]))
  }
  risk <- regmatches(flat, regexec(
    "OF THE ([0-9]+) BOOTSTRAP DRAWS, ([0-9]+) DRAWS HAD BOTH A SMALLER LRT VALUE", flat))[[1L]]
  data.frame(n_mplus = observations_read(out), n_expected = expected_n[[cond]],
             ll_k = parse_mplus_out(out)$ll,
             ll_k1_mplus = num("H0 Loglikelihood Value"),
             T_mplus = num("2 Times the Loglikelihood Difference"),
             p_mplus = num("Approximate P-Value"),
             draws_mplus = num("Successful Bootstrap Draws"),
             at_risk_mplus = if (length(risk)) as.numeric(risk[3L]) else 0,
             secs_mplus = if (ran) proc.time()[[3L]] - t0 else NA_real_)
}

# The observed models of a family are fitted on a worker; its tests are then
# run from the main process with the bootstrap draws spread over all workers
# (the result of blrt() does not depend on the number of processes).
fit_family <- function(i, families, col_names, y, data_file) {
  d <- utils::read.table(data_file(families$condition[i]), col.names = col_names,
                         na.strings = "-999")
  fit_fmm(d, y, classes = 1:families$max_k[i], model = families$model[i],
          residuals = families$residuals[i],
          starts = fmm_starts(200L, 20L, seed = 1L), verbose = FALSE)
}
test_family <- function(i, run, families, n_boot, cl) {
  t0 <- proc.time()[[3L]]
  res <- suppressWarnings(blrt(run, k = 2:families$max_k[i], n_boot = n_boot, seed = 1L,
                               verbose = FALSE, cl = cl))
  secs <- proc.time()[[3L]] - t0
  ll <- vapply(run$fits, `[[`, numeric(1), "loglik")
  flag <- function(what) vapply(res$k, function(k) {
    isTRUE(run$fits[[paste0("k", k)]]$status[[what]]) &&
      isTRUE(run$fits[[paste0("k", k - 1L)]]$status[[what]])
  }, logical(1))
  cbind(families[i, c("condition", "model", "residuals")], as.data.frame(res),
        ll_k1_fmmflow = unname(ll[paste0("k", res$k - 1L)]),
        observed_replicated = flag("replicated"), observed_admissible = flag("admissible"),
        secs_fmmflow = secs / nrow(res), row.names = NULL)
}

cl <- parallel::makeCluster(workers)
on.exit(parallel::stopCluster(cl), add = TRUE)
parallel::clusterExport(cl, c("helpers", "pkg_dir", "repo"))   # data_file() needs repo
invisible(parallel::clusterEvalQ(cl, {
  for (h in helpers) source(h)
  suppressPackageStartupMessages(library(OpenMx))
  pkgload::load_all(pkg_dir, quiet = TRUE)
  NULL
}))
t0 <- proc.time()[[3L]]
mp <- do.call(rbind, parallel::clusterApplyLB(
  cl, seq_len(nrow(tests)), mplus_one, tests = tests, work_root = work_root,
  col_names = col_names, y = y, n_boot = n_boot, expected_n = expected_n, reuse = reuse,
  observations_read = observations_read))
cat(sprintf("Mplus TECH14: %d tests, %d of them run now, in %.1f min\n", nrow(tests),
            sum(!is.na(mp$secs_mplus)), (proc.time()[[3L]] - t0) / 60))
wrong <- which(is.na(mp$n_mplus) | mp$n_mplus != mp$n_expected)
if (length(wrong)) {
  stop("Mplus read a wrong number of observations in: ",
       paste(sprintf("%s %s k = %d (%s instead of %d)", tests$condition[wrong],
                     tests$model[wrong], tests$k[wrong], mp$n_mplus[wrong],
                     mp$n_expected[wrong]), collapse = "; "), call. = FALSE)
}

results <- file.path(repo, "validation", "results")
dir.create(results, recursive = TRUE, showWarnings = FALSE)
cache <- file.path(results, "blrt_fmmflow.csv")
t0 <- proc.time()[[3L]]
if (reuse && file.exists(cache)) {
  fm <- utils::read.csv(cache, stringsAsFactors = FALSE)
  cat("fmmflow blrt(): results read from", cache, "\n")
} else {
  suppressPackageStartupMessages(library(OpenMx))
  pkgload::load_all(pkg_dir, quiet = TRUE)
  runs <- parallel::clusterApplyLB(cl, seq_len(nrow(families)), fit_family,
                                   families = families, col_names = col_names, y = y,
                                   data_file = data_file)
  fm <- do.call(rbind, lapply(seq_len(nrow(families)), function(i) {
    test_family(i, runs[[i]], families, n_boot, cl)
  }))
  utils::write.csv(fm, cache, row.names = FALSE)
  cat(sprintf("fmmflow blrt(): %d tests in %.1f min\n", nrow(tests),
              (proc.time()[[3L]] - t0) / 60))
}

key <- function(d) paste(d$condition, d$model, d$residuals, d$k)
m <- match(key(tests), key(fm))
stopifnot(!anyNA(m))
res <- cbind(tests[c("condition", "model", "residuals", "k")], mp)
res <- cbind(res, fm[m, c("ll_k1_fmmflow", "T", "p", "p_lower", "p_upper", "n_boot_used",
                           "n_nonreplicated", "n_negative", "n_refitted", "n_inadmissible",
                           "refit_gain_max", "T_boot_max", "observed_replicated",
                           "observed_admissible", "secs_fmmflow")])
names(res)[names(res) == "T"] <- "T_fmmflow"
names(res)[names(res) == "p"] <- "p_fmmflow"
res$d_ll_k1 <- round(res$ll_k1_fmmflow - res$ll_k1_mplus, 3)
res$d_T <- round(res$T_fmmflow - res$T_mplus, 3)
res$same_decision <- (res$p_mplus <= 0.05) == (res$p_fmmflow <= 0.05)
utils::write.csv(res, file.path(results, "blrt.csv"), row.names = FALSE)

options(width = 250)
print(res[c("condition", "model", "residuals", "k", "T_mplus", "T_fmmflow", "d_T", "p_mplus",
            "p_fmmflow", "p_lower", "p_upper", "same_decision", "draws_mplus",
            "at_risk_mplus", "n_nonreplicated", "n_inadmissible", "refit_gain_max",
            "T_boot_max", "observed_replicated", "observed_admissible")],
      row.names = FALSE, digits = 4)
proper <- res$observed_replicated & res$observed_admissible & !is.na(res$T_mplus)
cat(sprintf(paste0("\nTests: %d; Mplus gave a statistic for %d; both observed solutions ",
                   "proper in fmmflow: %d.\nAmong those %d: observed statistic identical to ",
                   "three decimals in %d; same decision at the .05 level in %d.\n"),
            nrow(res), sum(!is.na(res$T_mplus)), sum(proper), sum(proper),
            sum(abs(res$d_T[proper]) < 0.0015), sum(res$same_decision[proper])))
