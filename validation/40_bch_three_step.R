# Classification-error-corrected analyses: the BCH and three-step results
# computed from what fmmflow exports, against Mplus AUXILIARY (BCH) and
# (R3STEP), on the second tutorial data set (fmm_sim2; three classes, equal
# residual variances).
#
# Compared: the loglikelihood of the mixture model, the matrix of
# classification probabilities, the BCH weights case by case, the BCH class
# means of the distal outcome z with their standard errors, and the
# three-step multinomial logit of class membership on the covariate x.
#
# Usage, from the repository root:
#   Rscript validation/40_bch_three_step.R [repo = "."] [package dir = repo]

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
pkg_dir <- normalizePath(if (length(args) >= 2L) args[[2L]] else repo, winslash = "/")
for (h in file.path(repo, "validation", "R", c("mplus_syntax.R", "mplus_run.R"))) source(h)
suppressPackageStartupMessages(library(OpenMx))
pkgload::load_all(pkg_dir, quiet = TRUE)
options(width = 150)

y <- paste0("y", 1:6)
# (not "aux": Windows reserves that name, and git cannot store such a folder)
work <- file.path(repo, "validation", "mplus-9.1.1", "auxiliary")
dir.create(work, recursive = TRUE, showWarnings = FALSE)
d <- fmm_sim2[c("id", y, "x", "z", "class")]
out_data <- d
out_data[is.na(out_data)] <- -999
utils::write.table(out_data, file.path(work, "fmm_sim2.dat"), row.names = FALSE,
                   col.names = FALSE)
col_names <- c("id", y, "x", "z", "tclass")

# --- fmmflow -------------------------------------------------------------------
fit <- fit_fmm_single(fmm_sim2, y, k = 3, model = "fma", residuals = "equal",
                      starts = fmm_starts(200, 20, seed = 1))
ce <- classification_error(fit)
w <- bch_weights(fit)
z <- fmm_sim2$z
bch_mean <- colSums(w * z) / colSums(w)
bch_se <- sqrt(colSums(w^2 * (z - rep(bch_mean, each = length(z)))^2)) / abs(colSums(w))
three_step <- function(D, assigned, x) {            # reference: the last class
  X <- cbind(1, x)
  K <- nrow(D)
  negll <- function(g) {
    eta <- cbind(X %*% matrix(g, ncol = K - 1), 0)
    P <- exp(eta) / rowSums(exp(eta))
    -sum(log(rowSums(P * t(D[, assigned]))))
  }
  opt <- stats::optim(rep(0, 2 * (K - 1)), negll, method = "BFGS", hessian = TRUE,
                      control = list(reltol = 1e-12, maxit = 1000))
  matrix(c(opt$par, sqrt(diag(solve(opt$hessian)))), ncol = 2,
         dimnames = list(c("intercept.1", "x.1", "intercept.2", "x.2"), c("estimate", "se")))
}
ts <- three_step(ce$D, classify(fit), fmm_sim2$x)

# --- Mplus ---------------------------------------------------------------------
run_aux <- function(name, auxiliary, savedata = NULL) {
  inp <- mplus_input(preset_spec("fmm3"), 3L, data_file = "../fmm_sim2.dat",
                     names = col_names, y = y, idvar = "id", missing = "ALL (-999)",
                     processors = 2L, output = "TECH1")
  at <- grep("^  CLASSES", inp)
  inp <- append(inp, sprintf("  AUXILIARY = %s;", auxiliary), after = at)
  if (!is.null(savedata)) {
    inp <- c(inp, "SAVEDATA:", sprintf("  FILE = %s;", savedata), "  SAVE = BCHWEIGHTS;")
  }
  readLines(run_mplus(inp, file.path(work, name), name), warn = FALSE)
}
bch_out <- run_aux("bch", "z (BCH)", savedata = "bchw.dat")
r3_out <- run_aux("r3step", "x (R3STEP)")

section <- function(x, from, lines) {
  i <- grep(from, x, fixed = TRUE)
  if (!length(i)) return(paste("section not found:", from))
  x[i[1L]:min(length(x), i[1L] + lines)]
}
num <- function(x, pattern) {
  hit <- grep(pattern, x, value = TRUE)
  as.numeric(sub(".*\\s(-?[0-9.]+)\\s*$", "\\1", hit[1L]))
}

cat(sprintf("Loglikelihood: fmmflow %.3f | Mplus %.3f (BCH run), %.3f (R3STEP run)\n",
            fit$loglik, num(bch_out, "H0 Value"), num(r3_out, "H0 Value")))
cat("\nfmmflow, classification probabilities D (rows: latent class; columns: assigned):\n")
print(round(ce$D, 3))
cat("\nMplus:\n")
cat(section(bch_out, "Classification Probabilities for the Most Likely Latent Class Membership", 8),
    sep = "\n")
cat("\nfmmflow, logits:\n")
print(round(ce$logits, 3))
cat("\nMplus:\n")
cat(section(bch_out, "Logits for the Classification Probabilities", 8), sep = "\n")

cat("\n--- distal outcome z, BCH ---\nfmmflow (class means and standard errors, reported class order):\n")
print(round(rbind(mean = bch_mean, se = bch_se), 3))
cat("fmmflow class proportions:", round(fit$weights, 3), "\n\nMplus:\n")
cat(section(bch_out, "EQUALITY TESTS OF MEANS/PROBABILITIES ACROSS CLASSES", 18), sep = "\n")

# BCH weights case by case: Mplus saves them after the analysis variables
saved <- file.path(work, "bch", "bchw.dat")
if (file.exists(saved)) {
  m <- as.matrix(utils::read.table(saved, na.strings = "*"))
  cat(sprintf("\nMplus saved file: %d rows, %d columns\n", nrow(m), ncol(m)))
  # columns: six indicators, z, the three weights, id (see "Order and format of
  # variables" in the output). Mplus numbers its classes in its own order, so
  # the weight columns are matched to the fmmflow classes first.
  stopifnot(ncol(m) == 11L)
  mw <- m[match(fmm_sim2$id, m[, 11L]), 8:10]
  perms <- list(c(1, 2, 3), c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  gap <- vapply(perms, function(q) max(abs(mw[, q] - w)), numeric(1))
  cat(sprintf(paste0("BCH weights, case by case: largest absolute difference %.4f over %d ",
                     "cases and 3 classes (Mplus prints three decimals); Mplus classes %s ",
                     "are fmmflow classes 1, 2, 3\n"),
              min(gap), nrow(mw), paste(perms[[which.min(gap)]], collapse = ", ")))
}

cat("\n--- covariate x, three-step ---\nfmmflow (reference: reported class 3):\n")
print(round(ts, 3))
cat("\nMplus:\n")
cat(section(r3_out, "CATEGORICAL LATENT VARIABLE MULTINOMIAL LOGISTIC REGRESSIONS USING", 40),
    sep = "\n")
cat("\nMplus final class counts (to match class numbers):\n")
cat(section(r3_out, "FINAL CLASS COUNTS AND PROPORTIONS FOR THE LATENT CLASSES", 9), sep = "\n")

# --- the differences as numbers ---------------------------------------------------
# Everything is compared after the Mplus classes have been put in the order of
# the fmmflow classes (`q`, found from the BCH weights above). Mplus prints
# three decimals, so a difference of 0.0005 can be rounding alone.
stopifnot(file.exists(saved))
q <- perms[[which.min(gap)]]            # Mplus class q[j] is fmmflow class j
rows_of <- function(x, from, pattern, n) {
  i <- grep(from, x, fixed = TRUE)[1L]
  hit <- grep(pattern, x[i:length(x)], value = TRUE)[seq_len(n)]
  do.call(rbind, lapply(strsplit(trimws(hit), "\\s+"), function(p) as.numeric(p[-1L])))
}
D_mplus <- rows_of(bch_out, "Classification Probabilities for the Most Likely Latent Class Membership",
                   "^\\s+[1-3]\\s+[0-9.]+\\s+[0-9.]+\\s+[0-9.]+\\s*$", 3L)[q, q]
bch_mplus <- do.call(rbind, lapply(1:3, function(cl) {
  hit <- grep(sprintf("^\\s+Class %d\\s+-?[0-9.]+\\s+[0-9.]+\\s*$", cl), bch_out, value = TRUE)[1L]
  as.numeric(strsplit(trimws(hit), "\\s+")[[1L]][3:4])
}))[q, ]
# three-step: the Mplus parameterization whose reference class is fmmflow class 3
ref <- q[3L]
block <- if (ref == 3L) {
  from <- grep("3-STEP (FIXED LOGITS) PROCEDURE", r3_out, fixed = TRUE)[1L]
  r3_out[from:(grep("Parameterization using Reference Class 1", r3_out, fixed = TRUE)[1L] - 1L)]
} else {
  from <- grep(sprintf("Parameterization using Reference Class %d", ref), r3_out, fixed = TRUE)[1L]
  r3_out[from:min(length(r3_out), from + 14L)]
}
r3_value <- function(cl, what) {
  at <- if (what == "x") grep(sprintf("^\\s+C#%d\\s+ON\\s*$", cl), block)[1L] + 1L else {
    i0 <- grep("^\\s+Intercepts\\s*$", block)[1L]
    i0 + grep(sprintf("^\\s+C#%d\\s", cl), block[(i0 + 1L):length(block)])[1L]
  }
  as.numeric(strsplit(trimws(block[at]), "\\s+")[[1L]][2:3])
}
ts_mplus <- rbind(r3_value(q[1L], "intercept"), r3_value(q[1L], "x"),
                  r3_value(q[2L], "intercept"), r3_value(q[2L], "x"))
differences <- data.frame(
  quantity = c("loglikelihood", "classification probabilities", "BCH weights",
               "BCH class means", "BCH standard errors", "three-step coefficients",
               "three-step standard errors"),
  values_compared = c(1L, 9L, length(w), 3L, 3L, 4L, 4L),
  max_abs_difference = c(
    abs(round(fit$loglik, 3) - num(bch_out, "H0 Value")),
    max(abs(D_mplus - ce$D)), min(gap),
    max(abs(bch_mplus[, 1L] - bch_mean)), max(abs(bch_mplus[, 2L] - bch_se)),
    max(abs(ts_mplus[, 1L] - ts[, "estimate"])), max(abs(ts_mplus[, 2L] - ts[, "se"]))),
  stringsAsFactors = FALSE)
utils::write.csv(differences, file.path(repo, "validation", "results", "bch_three_step.csv"),
                 row.names = FALSE)
cat("\nLargest absolute differences between fmmflow and Mplus:\n")
print(differences, row.names = FALSE, digits = 3)
