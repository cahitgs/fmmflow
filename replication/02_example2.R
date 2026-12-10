# Example 2 of the tutorial: the packaged data set fmm_sim2 (moderate class
# separation, unequal class sizes, 10% missing values, a covariate and a
# distal outcome).
#
# Produces every number, table, and figure of the second example:
#   output/ex2_population.txt        generating parameters of fmm_sim2
#   output/ex2_enumeration.csv       LPA, FMA with class-varying and with equal
#                                    residual variances, k = 1..6
#   output/ex2_retained.txt          print() and summary() of the retained model
#   output/ex2_classification.txt    assignment against the generating classes,
#                                    classification error, shape and level
#   output/ex2_distal.csv            class means of the distal outcome: modal
#                                    assignment, BCH, and the generating values
#   output/ex2_covariate.csv         effect of the covariate on class membership:
#                                    modal assignment, three-step, generating values
#   output/ex2_alternatives.csv      the other presets, k = 1..4
#   output/ex2_blrt.csv, ex2_blrt_draws.csv   bootstrapped likelihood ratio tests
#   output/ex2_blrt_larger*.csv      the test of four against three classes
#                                    again, with a larger bootstrap budget
#   output/ex2_profiles.png          profile plot of the retained model
#   output/ex2_session.txt           software, hardware, and run times
#   output/ex2_values.csv            the numbers that the text of the article
#                                    cites and that are in no other table
#
# Usage, from the repository root:
#   Rscript replication/02_example2.R [repo = "."] [cores = 4] [n_boot = 99]
# Set FMMFLOW_DEV=1 to run against the source tree instead of the installed
# package.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
cores <- if (length(args) >= 2L) as.integer(args[[2L]]) else 4L
n_boot <- if (length(args) >= 3L) as.integer(args[[3L]]) else 99L
dev <- nzchar(Sys.getenv("FMMFLOW_DEV"))

suppressPackageStartupMessages(library(OpenMx))
if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
out <- file.path(repo, "replication", "output")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
timing <- list()
clock <- function(label, expr) {
  t0 <- proc.time()[[3L]]
  value <- expr
  timing[[label]] <<- proc.time()[[3L]] - t0
  value
}
options(width = 220)
ind <- paste0("y", 1:6)

sink(file.path(out, "ex2_population.txt"))
str(attr(fmm_sim2, "population"))
sink()

# --- Step 1 -------------------------------------------------------------------
print(suppressWarnings(check_fmm_data(fmm_sim2, ind)))

# --- Step 2: enumeration -------------------------------------------------------
st <- fmm_starts(n_initial = 200, n_final = 20, seed = 1)
lpa <- clock("lpa, k = 1..6", fit_fmm(fmm_sim2, ind, classes = 1:6, model = "lpa",
                                     starts = st, verbose = FALSE))
fma <- clock("fma, class-varying residual variances, k = 1..6",
             fit_fmm(fmm_sim2, ind, classes = 1:6, model = "fma", starts = st,
                     verbose = FALSE))
fma_eq <- clock("fma, equal residual variances, k = 1..6",
                fit_fmm(fmm_sim2, ind, classes = 1:6, model = "fma",
                        residuals = "equal", starts = st, verbose = FALSE))
# the residual-variance structure of every row, taken from the run that
# produced it (a run in which a class count failed has fewer rows)
runs <- list(lpa, fma, fma_eq)
enumeration <- do.call(rbind, lapply(runs, function(r) {
  cbind(fit_table(r), residuals = r$residuals)
}))
utils::write.csv(enumeration, file.path(out, "ex2_enumeration.csv"), row.names = FALSE)
show <- enumeration
num <- vapply(show, is.numeric, logical(1)) & !names(show) %in% c("k", "npar")
show[num] <- lapply(show[num], round, 2)
print(show, row.names = FALSE)

# --- alternative models (is a difference in fit a difference in kind?) ---------
alt_runs <- clock("fmm1, fmm2, fmm4, k = 1..4", {
  presets <- c("fmm1", "fmm2", "fmm4")
  stats::setNames(lapply(presets, function(m) {
    fit_fmm(fmm_sim2, ind, classes = 1:4, model = m, starts = st, verbose = FALSE)
  }), presets)
})
alternatives <- do.call(rbind, lapply(alt_runs, function(r) {
  cbind(fit_table(r), residuals = r$residuals)
}))
rownames(alternatives) <- NULL
utils::write.csv(alternatives, file.path(out, "ex2_alternatives.csv"), row.names = FALSE)

# --- Step 4: the retained model ------------------------------------------------
best <- fma_eq$fits$k3
sink(file.path(out, "ex2_retained.txt"))
print(best)
cat("\n")
print(summary(best))
sink()
ggplot2::ggsave(file.path(out, "ex2_profiles.png"), plot(best), width = 7, height = 4.3,
                dpi = 300)

# --- Step 5: classification, and what to do about its error ---------------------
# The generating classes are known here, so the estimated classes can be
# lined up with them; with real data this step does not exist.
truth <- attr(fmm_sim2, "population")
est_mu <- do.call(rbind, best$mu)
perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
distance <- vapply(perms, function(p) sum((truth$intercepts - est_mu[p, ])^2), numeric(1))
order_true <- perms[[which.min(distance)]]    # reported class of each generating class
ce <- classification_error(best)
sink(file.path(out, "ex2_classification.txt"))
cat("Reported class that corresponds to generating class 1, 2, 3:", order_true, "\n\n")
cat("Assignment against the generating classes:\n")
xt <- table(true = fmm_sim2$class, assigned = classify(best))
print(xt)
cat("\nShare assigned to the class that corresponds to their generating class:",
    round(sum(xt[cbind(1:3, order_true)]) / sum(xt), 3), "\n")
cat("\nClassification error (rows: latent class, columns: assigned class):\n")
print(round(ce$D, 3))
cat("\nLogits of the classification probabilities:\n")
print(round(ce$logits, 3))
cat("\nShape and level of the class differences:\n")
print(shape_level(best))
cat("\nTwo- against three-class solution:\n")
print(compare_classes(fma_eq$fits$k2, best))
sink()
# the matrix as the article prints it
writeLines(utils::capture.output(print(round(ce$D, 2))), file.path(out, "ex2_D.txt"))

# --- numbers cited in the text --------------------------------------------------
values <- c(
  n = best$n,
  share_correctly_assigned = sum(xt[cbind(1:3, order_true)]) / sum(xt),
  entropy = unname(best$indices["entropy"]),
  # by reported class
  avg_posterior = stats::setNames(best$avg_posterior, paste0("avg_posterior_class", 1:3)),
  proportion = stats::setNames(best$weights, paste0("proportion_class", 1:3)),
  count = stats::setNames(best$class_counts, paste0("count_class", 1:3)),
  # generating proportions, in the order of the reported classes
  generating = stats::setNames(truth$props[order(order_true)],
                               paste0("generating_proportion_class", 1:3)),
  realized = stats::setNames(as.numeric(table(fmm_sim2$class))[order(order_true)] / best$n,
                             paste0("realized_proportion_class", 1:3)),
  level_share_factor = shape_level(best)$share_level,
  level_share_elevation = shape_level(best, direction = "elevation")$share_level,
  gradient_max = best$diagnostics$gradient_max,
  ll_gain = best$diagnostics$ll_gain,
  condition_number = best$diagnostics$condition_number,
  missing_share = mean(is.na(as.matrix(fmm_sim2[ind]))),
  # classification probabilities: P(assigned class | latent class)
  stats::setNames(as.numeric(ce$D), paste0("D_latent", row(ce$D), "_assigned", col(ce$D))))
names(values) <- sub("^(avg_posterior|proportion|count|generating|realized)\\.", "", names(values))
write_values <- function() {
  secs <- unlist(timing)
  utils::write.csv(
    data.frame(name = c(names(values), paste("seconds:", names(secs))),
               value = c(unname(values), unname(secs))),
    file.path(out, "ex2_values.csv"), row.names = FALSE)
}
write_values()

# (a) A distal outcome: class means of z.
# Modal assignment treats the assigned class as the class. BCH weights every
# observation into every class with the weights that undo the classification
# error; the standard error is that of a weighted mean with fixed weights.
z <- fmm_sim2$z
w <- bch_weights(best)
modal <- classify(best)
bch_mean <- colSums(w * z) / colSums(w)
bch_se <- sqrt(colSums(w^2 * (z - rep(bch_mean, each = length(z)))^2)) / abs(colSums(w))
distal <- data.frame(
  generating_class = 1:3, reported_class = order_true,
  generating_value = truth$distal_means,
  mean_in_true_class = as.numeric(tapply(z, fmm_sim2$class, mean)),
  modal_mean = as.numeric(tapply(z, factor(modal, 1:3), mean))[order_true],
  modal_se = as.numeric(tapply(z, factor(modal, 1:3),
                               function(v) stats::sd(v) / sqrt(length(v))))[order_true],
  bch_mean = bch_mean[order_true], bch_se = bch_se[order_true])
utils::write.csv(distal, file.path(out, "ex2_distal.csv"), row.names = FALSE)
cat("\nDistal outcome, class means:\n")
print(distal, row.names = FALSE, digits = 3)

# (b) A covariate: multinomial logit of class membership on x.
# Three-step maximum likelihood (Vermunt, 2010): the assigned class W is
# an error-prone measurement of the class C, with known error
# P(W = s | C = c) = D[c, s]; the likelihood of an observation is
# sum over c of P(C = c | x) * D[c, W].
three_step <- function(D, assigned, x, reference = 1L) {
  K <- nrow(D)
  X <- cbind(1, x)
  others <- setdiff(seq_len(K), reference)
  negll <- function(g) {
    eta <- matrix(0, nrow(X), K)
    eta[, others] <- X %*% matrix(g, ncol = K - 1L)
    P <- exp(eta - apply(eta, 1L, max))
    P <- P / rowSums(P)
    -sum(log(rowSums(P * t(D[, assigned, drop = FALSE]))))
  }
  fit <- stats::optim(rep(0, ncol(X) * (K - 1L)), negll, method = "BFGS", hessian = TRUE)
  data.frame(class = rep(others, each = ncol(X)),
             term = rep(c("intercept", "x"), times = K - 1L),
             estimate = fit$par, se = sqrt(diag(solve(fit$hessian))))
}
ref <- order_true[1L]                         # the class that generating class 1 became
identity <- diag(3)                           # no classification error: the naive analysis
dimnames(identity) <- dimnames(ce$D)
naive <- three_step(identity, modal, fmm_sim2$x, reference = ref)
corrected <- three_step(ce$D, modal, fmm_sim2$x, reference = ref)
covariate <- data.frame(
  generating_class = rep(2:3, each = 2), term = rep(c("intercept", "x"), 2),
  generating_value = c(t(truth$covariate)))
pick <- function(tab) {
  i <- match(paste(rep(order_true[2:3], each = 2), covariate$term),
             paste(tab$class, tab$term))
  tab[i, c("estimate", "se")]
}
covariate <- cbind(covariate, modal = pick(naive), three_step = pick(corrected))
utils::write.csv(covariate, file.path(out, "ex2_covariate.csv"), row.names = FALSE)
cat("\nCovariate, multinomial logit coefficients (reference: generating class 1):\n")
print(covariate, row.names = FALSE, digits = 3)

# --- Step 6: bootstrapped likelihood ratio tests -------------------------------
cl <- parallel::makeCluster(cores)
parallel::clusterExport(cl, c("dev", "repo"))
invisible(parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages(library(OpenMx))
  if (dev) pkgload::load_all(repo, quiet = TRUE) else library(fmmflow)
  NULL
}))
boot_starts <- eval(formals(blrt)$starts)       # the default budget of blrt()
note_warning <- function(w) {
  cat("blrt() warning:", conditionMessage(w), "\n")
  invokeRestart("muffleWarning")
}
tests <- clock(sprintf("BLRT, equal residual variances, k = 2..4, %d draws, %d/%d starts, %d processes",
                       n_boot, boot_starts$n_initial, boot_starts$n_final, cores),
               withCallingHandlers(blrt(fma_eq, k = 2:4, n_boot = n_boot, seed = 1, cl = cl),
                                   warning = note_warning))
print(tests)
writeLines(utils::capture.output(print(tests)), file.path(out, "ex2_blrt.txt"))
utils::write.csv(as.data.frame(tests), file.path(out, "ex2_blrt.csv"), row.names = FALSE)
utils::write.csv(attr(tests, "draws"), file.path(out, "ex2_blrt_draws.csv"),
                 row.names = FALSE)
# Does the test on which the conclusion rests (four classes against three)
# depend on the bootstrap budget? The test again with 100/20 starts, on new
# bootstrap samples (the seeds of a test depend on its place in the call).
tests_larger <- clock(sprintf("BLRT, equal residual variances, k = 4, %d draws, 100/20 starts, %d processes",
                              n_boot, cores),
                      withCallingHandlers(
                        blrt(fma_eq, k = 4, n_boot = n_boot, seed = 1, cl = cl,
                             starts = fmm_starts(n_initial = 100, n_final = 20)),
                        warning = note_warning))
parallel::stopCluster(cl)
print(tests_larger)
writeLines(utils::capture.output(print(tests_larger)), file.path(out, "ex2_blrt_larger.txt"))
utils::write.csv(as.data.frame(tests_larger), file.path(out, "ex2_blrt_larger.csv"),
                 row.names = FALSE)
utils::write.csv(attr(tests_larger, "draws"), file.path(out, "ex2_blrt_larger_draws.csv"),
                 row.names = FALSE)

write_values()                               # now with the run times of the tests

sink(file.path(out, "ex2_session.txt"))
cat("fmmflow", as.character(utils::packageVersion("fmmflow")),
    if (dev) "(source tree)" else "(installed)", "| run on",
    format(Sys.time(), "%Y-%m-%d %H:%M"), "\n")
si <- Sys.info()
cat("System:", si[["sysname"]], si[["release"]], si[["version"]], "\n")
cat("Logical processors:", parallel::detectCores(), "| processes used for the BLRT:", cores,
    "| everything else on one process\nRun times (seconds):\n")
for (nm in names(timing)) cat(sprintf("  %-66s %8.1f\n", nm, timing[[nm]]))
sink()
cat("\nDone. Results in replication/output\n")
