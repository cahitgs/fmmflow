# Benchmark grid, part 4: fmm2 solutions that fmmflow calls proper where
# Mplus reports a negative factor variance.
#
# Mplus does not bound variances; fmmflow bounds a free factor variance at
# 1e-6. Where the unbounded maximum has a negative factor variance, the
# highest likelihood in fmmflow's parameter space lies at the bound, and a
# proper interior solution that fmmflow reports can only be a local maximum.
# This script looks for the boundary solution directly: the models concerned
# are fitted again with additional starts in which the free factor variances
# are small (0.005 to 0.5), and the loglikelihood found is compared with the
# one in the grid (validation/results/grid.csv).
#
# Usage, from the repository root (after 21_grid_report.R):
#   Rscript validation/26_fmm2_boundary.R [repo = "."] [workers = 4] [package dir = repo]
# Writes validation/results/fmm2_boundary.csv.

args <- commandArgs(trailingOnly = TRUE)
repo <- normalizePath(if (length(args) >= 1L) args[[1L]] else ".", winslash = "/")
workers <- if (length(args) >= 2L) as.integer(args[[2L]]) else 4L
pkg_dir <- normalizePath(if (length(args) >= 3L) args[[3L]] else repo, winslash = "/")

g <- utils::read.csv(file.path(repo, "validation", "results", "grid.csv"),
                     stringsAsFactors = FALSE)
todo <- g[g$model == "fmm2" & g$k > 1L & g$fmmflow_converged & g$fmmflow_replicated &
            g$fmmflow_admissible & grepl("negative variance", g$mplus_flags),
          c("condition", "k", "ll_mplus", "ll_fmmflow", "fmmflow_reps")]
out_file <- file.path(repo, "validation", "results", "fmm2_boundary.csv")
if (!nrow(todo)) {
  cat("No fmm2 model is reported as proper by fmmflow where Mplus has a negative variance.\n")
  utils::write.csv(todo, out_file, row.names = FALSE)
  quit(save = "no")
}

y <- paste0("y", 1:6)
col_names <- c("id", y, "tclass")
data_file <- function(condition) {
  if (condition == "easy") file.path(repo, "inst", "extdata", "fmm_demo.dat")
  else file.path(repo, "validation", "data", paste0(condition, ".dat"))
}
one <- function(i, todo, col_names, y, data_file) {
  d <- utils::read.table(data_file(todo$condition[i]), col.names = col_names,
                         na.strings = "-999")
  k <- todo$k[i]
  # the parameter vector of the model, by the package's own construction
  ns <- asNamespace("fmmflow")
  vi <- ns$internal_names(length(y))
  X <- stats::setNames(d[y], vi)
  plan <- ns$preset_plan("fmm2")
  base <- OpenMx::omxGetParameters(
    ns$build_mixture_model(X, vi, k, plan, ns$base_values(X, k, plan, 1L)))
  info <- ns$parse_labels(names(base), vi)
  psi <- info$matrix == "psi" & !is.na(info$class)
  extra <- lapply(seq_len(40L), function(s) {
    set.seed(1000L + s)
    v <- ns$uniform_values(base, X, k, vi, plan)
    v[psi] <- exp(stats::runif(sum(psi), log(0.005), log(0.5)))
    v
  })
  f <- fit_fmm_single(d, y, k = k, model = "fmm2", starts = fmm_starts(200L, 20L, seed = 1L),
                      init = extra)
  data.frame(ll_with_small_variance_starts = f$loglik, converged = f$status$converged,
             replicated = f$status$replicated, admissible = f$status$admissible,
             note = if (is.na(f$status$note)) "" else f$status$note, stringsAsFactors = FALSE)
}
cl <- parallel::makeCluster(min(workers, nrow(todo)))
parallel::clusterExport(cl, c("pkg_dir", "repo"))
invisible(parallel::clusterEvalQ(cl, {
  suppressPackageStartupMessages(library(OpenMx))
  pkgload::load_all(pkg_dir, quiet = TRUE)
  NULL
}))
res <- do.call(rbind, parallel::clusterApplyLB(cl, seq_len(nrow(todo)), one, todo = todo,
                                              col_names = col_names, y = y,
                                              data_file = data_file))
version <- parallel::clusterEvalQ(cl, as.character(utils::packageVersion("fmmflow")))[[1L]]
parallel::stopCluster(cl)
res <- cbind(todo, res)
res$gain <- round(res$ll_with_small_variance_starts - res$ll_fmmflow, 4L)
utils::write.csv(res, out_file, row.names = FALSE)
options(width = 220)
cat("fmmflow", version, "\n")
print(res, row.names = FALSE, digits = 9)
