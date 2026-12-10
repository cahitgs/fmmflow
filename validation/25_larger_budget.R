# Benchmark grid, part 3: the models in which fmmflow ended below Mplus.
#
# For every mixture model for which Mplus reports a replicated and proper
# solution and fmmflow, with the budget of the grid, reports a lower
# loglikelihood (validation/results/grid.csv), fmmflow is run again with a
# larger budget. If it then reaches the Mplus loglikelihood, the difference
# was a matter of the number of starts and not of the model being fitted.
#
# Usage, from the repository root (after 21_grid_report.R):
#   Rscript validation/25_larger_budget.R [repo = "."] [workers = 4] [package dir = repo]
#                                         [n_initial = 1000] [n_final = 50]
# Writes validation/results/larger_budget.csv.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 4L
pkg_dir <- normalizePath(if (length(args) >= 3L) args[[3L]] else repo, winslash = "/")
n_initial <- if (length(args) >= 4L) as.integer(args[[4L]]) else 1000L
n_final <- if (length(args) >= 5L) as.integer(args[[5L]]) else 50L

g <- utils::read.csv(file.path(repo, "validation", "results", "grid.csv"),
                     stringsAsFactors = FALSE)
todo <- g[g$distinct & g$k > 1L & g$mplus_replicated & g$mplus_proper &
            !g$same_ll_3dp & g$d_ll < 0,
          c("condition", "model", "residuals", "k", "ll_mplus", "ll_fmmflow", "fmmflow_reps")]
out_file <- file.path(repo, "validation", "results", "larger_budget.csv")
if (!nrow(todo)) {
  cat("fmmflow reaches the Mplus loglikelihood in every model for which Mplus reports",
      "a replicated and proper solution; nothing to rerun.\n")
  utils::write.csv(cbind(todo, ll_larger = numeric(0), reps_larger = integer(0)), out_file,
                   row.names = FALSE)
  quit(save = "no")
}

y <- paste0("y", 1:6)
col_names <- c("id", y, "tclass")
data_file <- function(condition) {
  if (condition == "easy") file.path(repo, "inst", "extdata", "fmm_demo.dat")
  else file.path(repo, "validation", "data", paste0(condition, ".dat"))
}
one <- function(i, todo, n_initial, n_final, col_names, y, data_file) {
  d <- utils::read.table(data_file(todo$condition[i]), col.names = col_names,
                         na.strings = "-999")
  t0 <- proc.time()[[3L]]
  # all class counts up to k in one run, as in the grid, so that the search
  # for k classes also starts next to the (k - 1)-class solution
  run <- fit_fmm(d, y, classes = 1:todo$k[i], model = todo$model[i],
                 residuals = todo$residuals[i],
                 starts = fmm_starts(n_initial, n_final, seed = 1L), verbose = FALSE)
  f <- run$fits[[paste0("k", todo$k[i])]]
  data.frame(ll_larger = f$loglik, reps_larger = f$best_ll_replications,
             final_starts = n_final, converged = f$status$converged,
             replicated = f$status$replicated, admissible = f$status$admissible,
             minutes = (proc.time()[[3L]] - t0) / 60)
}
cl <- parallel::makeCluster(min(workers, nrow(todo)))
parallel::clusterExport(cl, c("pkg_dir", "repo"))
invisible(parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages(library(OpenMx))
  pkgload::load_all(pkg_dir, quiet = TRUE)
  NULL
}))
res <- do.call(rbind, parallel::clusterApplyLB(
  cl, seq_len(nrow(todo)), one, todo = todo, n_initial = n_initial, n_final = n_final,
  col_names = col_names, y = y, data_file = data_file))
version <- parallel::clusterEvalQ(cl, as.character(utils::packageVersion("fmmflow")))[[1L]]
parallel::stopCluster(cl)

res <- cbind(todo, res)
res$d_ll_larger <- round(res$ll_larger - res$ll_mplus, 4L)
res$reaches_mplus <- abs(round(res$ll_larger, 3L) - res$ll_mplus) < 5e-4
utils::write.csv(res, out_file, row.names = FALSE)
options(width = 200)
cat(sprintf("fmmflow %s | %d/%d starts\n", version, n_initial, n_final))
print(res, row.names = FALSE, digits = 9)
