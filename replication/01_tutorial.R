# Example 1 of the tutorial: the packaged data set fmm_sim.
#
# Produces every number, table, and figure of Section 4 for this example:
#   output/ex1_population.csv        generating parameters of fmm_sim
#   output/ex1_enumeration.csv       class enumeration, LPA and FMA, k = 1..6
#   output/ex1_alternatives.csv      the other presets, k = 1..4
#   output/ex1_retained.txt          print() and summary() of the retained model
#   output/ex1_classification.txt    assignment against the generating classes,
#                                    classification error, shape and level
#   output/ex1_blrt.csv              bootstrapped likelihood ratio tests
#   output/ex1_blrt_draws.csv        one row per bootstrap draw
#   output/ex1_blrt_equal*.csv       the same with equal residual variances
#   output/ex1_blrt_equal_larger*.csv  the test of four against three classes
#                                    again, with a larger bootstrap budget
#   output/ex1_observed_check.csv    the four-class solution with equal residual
#                                    variances, searched with 1,000/50 starts
#   output/ex1_profiles.png          Figure 1
#   output/ex1_session.txt           software, hardware, and run times
#   output/ex1_values.csv            the numbers that the text of the article
#                                    cites and that are in no other table
#
# Usage, from the repository root:
#   Rscript replication/01_tutorial.R [repo = "."] [cores = 4] [n_boot = 99]
# Set the environment variable FMMFLOW_DEV=1 to run against the source tree
# instead of the installed package.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
cores <- if (length(args) >= 2L) as.integer(args[[2L]]) else 4L
n_boot <- if (length(args) >= 3L) as.integer(args[[3L]]) else 99L
dev <- nzchar(Sys.getenv("FMMFLOW_DEV"))

attach_fmmflow <- function() {
  suppressPackageStartupMessages(library(OpenMx))
  if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
}
attach_fmmflow()
out <- file.path(repo, "replication", "output")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
timing <- list()
clock <- function(label, expr) {
  t0 <- proc.time()[[3L]]
  value <- expr
  timing[[label]] <<- proc.time()[[3L]] - t0
  value
}

# --- the data: regenerated from its seed and compared with the packaged copy --
set.seed(20260619)
regenerated <- simulate_fmm()
stopifnot(identical(regenerated, fmm_sim))
pop <- attr(fmm_sim, "population")
ind <- paste0("y", 1:6)
population <- rbind(
  data.frame(parameter = "class proportion", class = seq_along(pop$props),
             indicator = NA, value = pop$props),
  data.frame(parameter = "intercept", class = rep(seq_along(pop$props), times = 6),
             indicator = rep(ind, each = length(pop$props)), value = c(pop$intercepts)),
  data.frame(parameter = "loading", class = rep(seq_along(pop$props), times = 6),
             indicator = rep(ind, each = length(pop$props)), value = c(pop$loadings)),
  data.frame(parameter = "residual variance", class = rep(seq_along(pop$props), times = 6),
             indicator = rep(ind, each = length(pop$props)), value = c(pop$resid_sd^2)),
  data.frame(parameter = "factor mean", class = seq_along(pop$props), indicator = NA,
             value = pop$factor_mean),
  data.frame(parameter = "factor variance", class = seq_along(pop$props),
             indicator = NA, value = pop$factor_sd^2))
utils::write.csv(population, file.path(out, "ex1_population.csv"), row.names = FALSE)

# --- Step 1 -------------------------------------------------------------------
print(check_fmm_data(fmm_sim, ind))

# --- Step 2: enumeration -------------------------------------------------------
st_demo   <- fmm_starts(n_initial = 50,  n_final = 5,  seed = 1)   # classroom demo
st_report <- fmm_starts(n_initial = 200, n_final = 20, seed = 1)   # reporting grade
lpa <- clock("lpa, k = 1..6, 200/20 starts",
             fit_fmm(fmm_sim, ind, classes = 1:6, model = "lpa", starts = st_report,
                     verbose = FALSE))
fma <- clock("fma, k = 1..6, 200/20 starts",
             fit_fmm(fmm_sim, ind, classes = 1:6, model = "fma", starts = st_report,
                     verbose = FALSE))
enumeration <- fit_table(list(lpa, fma))
utils::write.csv(enumeration, file.path(out, "ex1_enumeration.csv"), row.names = FALSE)
options(width = 220)
print(fit_table(list(lpa, fma), digits = 2), row.names = FALSE)

# the classroom budget: which models end at the same loglikelihood?
lpa_demo <- clock("lpa, k = 1..6, 50/5 starts",
                  fit_fmm(fmm_sim, ind, classes = 1:6, model = "lpa", starts = st_demo,
                          verbose = FALSE))
fma_demo <- clock("fma, k = 1..6, 50/5 starts",
                  fit_fmm(fmm_sim, ind, classes = 1:6, model = "fma", starts = st_demo,
                          verbose = FALSE))
demo <- fit_table(list(lpa_demo, fma_demo))
budget <- data.frame(model = enumeration$model, k = enumeration$k,
                     LL_report = enumeration$LL, LL_demo = demo$LL,
                     same = abs(enumeration$LL - demo$LL) < 5e-4,
                     reps_report = enumeration$best_ll_reps, reps_demo = demo$best_ll_reps)
utils::write.csv(budget, file.path(out, "ex1_budgets.csv"), row.names = FALSE)
cat("\nClassroom budget against reporting budget:\n")
print(budget, row.names = FALSE)

# --- alternative models (is a difference in fit a difference in kind?) ---------
alt_runs <- clock("fmm1, fmm2, fmm3, fmm4, k = 1..4, 200/20 starts", {
  presets <- c("fmm1", "fmm2", "fmm3", "fmm4")
  stats::setNames(lapply(presets, function(m) {
    fit_fmm(fmm_sim, ind, classes = 1:4, model = m, starts = st_report, verbose = FALSE)
  }), presets)
})
alternatives <- fit_table(unname(alt_runs))
utils::write.csv(alternatives, file.path(out, "ex1_alternatives.csv"), row.names = FALSE)
# fmm3 is the FMA with residual variances held equal across classes
fma_equal <- alt_runs$fmm3
# Its four-class solution carries the test of four against three classes in
# Step 6. Is the loglikelihood found with 200/20 starts the highest one? The
# same model with five times the budget.
big <- clock("fma, equal residual variances, k = 1..4, 1000/50 starts",
             fit_fmm(fmm_sim, ind, classes = 1:4, model = "fma", residuals = "equal",
                     starts = fmm_starts(n_initial = 1000, n_final = 50, seed = 1),
                     verbose = FALSE))
observed_check <- data.frame(
  k = 1:4,
  LL_200_20 = vapply(fma_equal$fits, `[[`, numeric(1), "loglik"),
  reps_200_20 = vapply(fma_equal$fits, `[[`, numeric(1), "best_ll_replications"),
  LL_1000_50 = vapply(big$fits, `[[`, numeric(1), "loglik"),
  reps_1000_50 = vapply(big$fits, `[[`, numeric(1), "best_ll_replications"))
observed_check$same <- abs(observed_check$LL_200_20 - observed_check$LL_1000_50) < 5e-4
utils::write.csv(observed_check, file.path(out, "ex1_observed_check.csv"), row.names = FALSE)
cat("\nEqual residual variances, 200/20 against 1000/50 starts:\n")
print(observed_check, row.names = FALSE)

# --- Step 4: the retained model ------------------------------------------------
best <- fma$fits$k3
sink(file.path(out, "ex1_retained.txt"))
print(best)
cat("\n")
print(summary(best))
sink()
p <- plot(best)
ggplot2::ggsave(file.path(out, "ex1_profiles.png"), p, width = 7, height = 4.3, dpi = 300)

# --- Step 5: classification ----------------------------------------------------
sink(file.path(out, "ex1_classification.txt"))
cat("Assignment against the generating classes:\n")
print(table(true = fmm_sim$class, assigned = classify(best)))
cat("\nClassification error:\n")
print(lapply(classification_error(best)[c("avg_posterior", "D", "logits")], round, 3))
cat("\nShape and level of the class differences:\n")
print(shape_level(best))
cat("\nFour-class LPA, for contrast:\n")
print(shape_level(lpa$fits$k4))
cat("\nClasses of the two- and three-class FMA:\n")
print(compare_classes(fma$fits$k2, best))
cat("\nThree classes with class-specific and with equal residual variances:\n")
print(compare_classes(best, fma_equal$fits$k3))
sink()

# --- numbers cited in the text --------------------------------------------------
xt <- table(true = fmm_sim$class, assigned = classify(best))
split23 <- compare_classes(fma$fits$k2, best)$crosstab
same_assignment <- compare_classes(best, fma_equal$fits$k3)$crosstab
lam <- best$estimates[best$estimates$matrix == "lambda", ]
se_gap <- abs(best$estimates$se - best$estimates$se_robust)
values <- c(
  n = best$n,
  # cases assigned to the class that generated them (classes matched by size
  # of overlap; the generating classes are numbered in the reverse order)
  correctly_assigned = sum(apply(xt, 1, max)),
  # the two-class solution against the three-class solution, row by row
  k2_class1_n = sum(split23[1, ]), k2_class2_n = sum(split23[2, ]),
  k2_class1_to_k3_class1 = split23[1, 1], k2_class1_to_k3_class2 = split23[1, 2],
  k2_class1_to_k3_class3 = split23[1, 3], k2_class2_to_k3_class3 = split23[2, 3],
  k3_class3_n = sum(split23[, 3]),
  same_class_equal_and_class_specific = sum(apply(same_assignment, 1, max)),
  level_share_fma3_factor = shape_level(best)$share_level,
  level_share_fma3_elevation = shape_level(best, direction = "elevation")$share_level,
  level_share_lpa4_elevation = shape_level(lpa$fits$k4)$share_level,
  loading_min = min(lam$estimate), loading_max = max(lam$estimate),
  se_max_abs_difference = max(se_gap),
  se_max_rel_difference = max(se_gap / best$estimates$se),
  gradient_max = best$diagnostics$gradient_max,
  ll_gain = best$diagnostics$ll_gain,
  condition_number = best$diagnostics$condition_number,
  classification_min_diagonal = min(diag(classification_error(best)$D)))
write_values <- function() {
  secs <- unlist(timing)
  utils::write.csv(
    data.frame(name = c(names(values), paste("seconds:", names(secs))),
               value = c(unname(values), unname(secs))),
    file.path(out, "ex1_values.csv"), row.names = FALSE)
}
write_values()

# --- Step 6: bootstrapped likelihood ratio tests -------------------------------
cl <- parallel::makeCluster(cores)
parallel::clusterExport(cl, c("dev", "repo"))
invisible(parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages(library(OpenMx))
  if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
  NULL
}))
# The retained specification (class-specific residual variances). The
# four-class solution is not admissible, and blrt() says so: the test of four
# against three classes is run to show what such a test looks like.
boot_starts <- eval(formals(blrt)$starts)       # the default budget of blrt()
tests <- clock(sprintf("BLRT, class-specific residual variances, k = 2..4, %d draws, %d/%d starts, %d processes",
                       n_boot, boot_starts$n_initial, boot_starts$n_final, cores),
               withCallingHandlers(
                 blrt(fma, k = 2:4, n_boot = n_boot, seed = 1, cl = cl),
                 warning = function(w) {
                   cat("blrt() warning:", conditionMessage(w), "\n")
                   invokeRestart("muffleWarning")
                 }))
print(tests)
writeLines(utils::capture.output(print(tests)), file.path(out, "ex1_blrt.txt"))
utils::write.csv(as.data.frame(tests), file.path(out, "ex1_blrt.csv"), row.names = FALSE)
utils::write.csv(attr(tests, "draws"), file.path(out, "ex1_blrt_draws.csv"),
                 row.names = FALSE)
# The same tests with residual variances held equal across classes, a model
# whose likelihood is bounded.
tests_equal <- clock(sprintf("BLRT, equal residual variances, k = 2..4, %d draws, %d/%d starts, %d processes",
                             n_boot, boot_starts$n_initial, boot_starts$n_final, cores),
                     withCallingHandlers(
                       blrt(fma_equal, k = 2:4, n_boot = n_boot, seed = 1, cl = cl),
                       warning = function(w) {
                         cat("blrt() warning:", conditionMessage(w), "\n")
                         invokeRestart("muffleWarning")
                       }))
print(tests_equal)
writeLines(utils::capture.output(print(tests_equal)), file.path(out, "ex1_blrt_equal.txt"))
utils::write.csv(as.data.frame(tests_equal), file.path(out, "ex1_blrt_equal.csv"),
                 row.names = FALSE)
utils::write.csv(attr(tests_equal, "draws"), file.path(out, "ex1_blrt_equal_draws.csv"),
                 row.names = FALSE)
# Does the test on which the conclusion rests (four classes against three)
# depend on the bootstrap budget? The test again with 100/20 starts, on new
# bootstrap samples (the seeds of a test depend on its place in the call).
tests_larger <- clock(sprintf("BLRT, equal residual variances, k = 4, %d draws, 100/20 starts, %d processes",
                              n_boot, cores),
                      withCallingHandlers(
                        blrt(fma_equal, k = 4, n_boot = n_boot, seed = 1, cl = cl,
                             starts = fmm_starts(n_initial = 100, n_final = 20)),
                        warning = function(w) {
                          cat("blrt() warning:", conditionMessage(w), "\n")
                          invokeRestart("muffleWarning")
                        }))
parallel::stopCluster(cl)
print(tests_larger)
writeLines(utils::capture.output(print(tests_larger)),
           file.path(out, "ex1_blrt_equal_larger.txt"))
utils::write.csv(as.data.frame(tests_larger), file.path(out, "ex1_blrt_equal_larger.csv"),
                 row.names = FALSE)
utils::write.csv(attr(tests_larger, "draws"),
                 file.path(out, "ex1_blrt_equal_larger_draws.csv"), row.names = FALSE)

write_values()                               # now with the run times of the tests

# --- software, hardware, run times ---------------------------------------------
sink(file.path(out, "ex1_session.txt"))
cat("fmmflow", as.character(utils::packageVersion("fmmflow")),
    if (dev) "(source tree)" else "(installed)", "\n")
cat("Run on", format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
si <- Sys.info()
cat("System:", si[["sysname"]], si[["release"]], si[["version"]], "\n")
processor_name <- function() {
  if (.Platform$OS.type == "windows") {
    out <- tryCatch(suppressWarnings(system2(
      "powershell", c("-NoProfile", "-Command", "(Get-CimInstance Win32_Processor).Name"),
      stdout = TRUE, stderr = FALSE)), error = function(e) character(0))
    out <- trimws(out[nzchar(trimws(out))])
    return(if (length(out)) out[1L] else Sys.getenv("PROCESSOR_IDENTIFIER"))
  }
  cpu <- tryCatch(readLines("/proc/cpuinfo"), error = function(e) character(0))
  hit <- grep("^model name", cpu, value = TRUE)
  if (length(hit)) return(trimws(sub("^[^:]*:", "", hit[1L])))
  tryCatch(system2("sysctl", c("-n", "machdep.cpu.brand_string"), stdout = TRUE),
           error = function(e) "")
}
cat("Processor:", processor_name(), "\n")
cat("Logical processors:", parallel::detectCores(), "| processes used for the BLRT:",
    cores, "| everything else on one process\n")
cat("OpenMx optimizer:", best$control$optimizer, "| threads:",
    format(OpenMx::mxOption(NULL, "Number of Threads")), "\n\nRun times (seconds):\n")
for (nm in names(timing)) cat(sprintf("  %-58s %8.1f\n", nm, timing[[nm]]))
cat("\n")
print(utils::sessionInfo())
sink()
cat("\nDone. Results in replication/output\n")
