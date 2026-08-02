#' Bootstrapped likelihood ratio test for k vs k - 1 classes
#'
#' Parametric bootstrap (McLachlan, 1987; recommended over LMR by Nylund,
#' Asparouhov, & Muthen, 2007): for each tested `k`, `n_boot` datasets are
#' generated from the fitted (k - 1)-class model, both models are refitted on
#' each bootstrap sample, and the observed likelihood ratio statistic
#' `T = 2 * (LL_k - LL_{k-1})` is compared with the bootstrap distribution.
#' The p-value is `(1 + #(T_b >= T_obs)) / (n_used + 1)`.
#'
#' The Mplus LMR/VLMR test is a proprietary analytic approximation and is
#' intentionally not provided; the BLRT is the recommended alternative.
#' Bootstrap samples are generated complete (no missing data), a documented
#' limitation when the original data contain missingness.
#'
#' This is expensive: each bootstrap draw refits two mixture models. The
#' default `starts` are deliberately small; increase `n_boot` (e.g. 99 or
#' 499) and starts for publication use.
#'
#' @param run A `fmmflow_run` from [fit_fmm()].
#' @param k Integer vector of class counts to test against `k - 1`. Defaults
#'   to every `k >= 2` in `run` whose `k - 1` neighbour is also present.
#' @param n_boot Number of bootstrap replicates.
#' @param starts [fmm_starts()] control for the bootstrap refits.
#' @param seed Master seed for reproducibility.
#' @param verbose Print progress.
#'
#' @return A data frame of class `fmm_blrt` with columns `k`, `T` (observed
#'   statistic), `p`, `n_boot_used`, and `n_failed` (replicates dropped
#'   because a refit errored).
#'
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:3, model = "lpa",
#'                starts = fmm_starts(6, 2, seed = 1), verbose = FALSE)
#' blrt(run, k = 2, n_boot = 5, seed = 1)  # tiny n_boot for speed
#' }
#' @export
blrt <- function(run, k = NULL, n_boot = 49L,
                 starts = fmm_starts(n_initial = 4L, n_final = 1L),
                 seed = NULL, verbose = TRUE) {
  stopifnot(inherits(run, "fmmflow_run"))
  ks <- vapply(run$fits, `[[`, integer(1), "k")
  if (is.null(k)) k <- ks[ks >= 2L & (ks - 1L) %in% ks]
  k <- sort(unique(as.integer(k)))
  bad <- k[!(k %in% ks) | !((k - 1L) %in% ks)]
  if (length(bad)) {
    stop("Both k and k - 1 must be present in `run` (missing for k = ",
         paste(bad, collapse = ", "), ").", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  out <- lapply(k, function(kk) {
    f0 <- run$fits[[paste0("k", kk - 1L)]]
    f1 <- run$fits[[paste0("k", kk)]]
    t_obs <- 2 * (f1$loglik - f0$loglik)
    boot_seeds <- sample.int(1e7L, n_boot)
    t_boot <- rep(NA_real_, n_boot)
    for (b in seq_len(n_boot)) {
      if (verbose && (b == 1L || b %% 10L == 0L)) {
        message(sprintf("BLRT k = %d: bootstrap %d/%d", kk, b, n_boot))
      }
      set.seed(boot_seeds[b])
      dat_b <- generate_from_fit(f0, f0$n)
      st <- starts
      st$seed <- boot_seeds[b]
      ll0 <- tryCatch(
        fit_fmm_single(dat_b, run$indicators, k = kk - 1L, model = run$model,
                       residuals = run$residuals, starts = st,
                       verbose = FALSE)$loglik,
        error = function(e) NA_real_)
      ll1 <- tryCatch(
        fit_fmm_single(dat_b, run$indicators, k = kk, model = run$model,
                       residuals = run$residuals, starts = st,
                       verbose = FALSE)$loglik,
        error = function(e) NA_real_)
      t_boot[b] <- 2 * (ll1 - ll0)
    }
    used <- is.finite(t_boot)
    n_failed <- sum(!used)
    if (n_failed > 0.1 * n_boot) {
      warning("BLRT k = ", kk, ": ", n_failed, "/", n_boot,
              " bootstrap refits failed.", call. = FALSE)
    }
    p <- (1 + sum(t_boot[used] >= t_obs)) / (sum(used) + 1)
    data.frame(k = kk, T = t_obs, p = p, n_boot_used = sum(used),
               n_failed = n_failed)
  })
  res <- do.call(rbind, out)
  class(res) <- c("fmm_blrt", "data.frame")
  res
}

# Draw a complete dataset from a fitted mixture's implied distribution.
generate_from_fit <- function(fit, n) {
  J <- length(fit$indicators)
  cls <- sample.int(fit$k, n, replace = TRUE, prob = fit$weights)
  X <- matrix(NA_real_, n, J)
  for (kk in seq_len(fit$k)) {
    rows <- which(cls == kk)
    if (!length(rows)) next
    R <- chol(fit$sigma[[kk]])
    Z <- matrix(stats::rnorm(length(rows) * J), length(rows), J)
    X[rows, ] <- sweep(Z %*% R, 2, fit$mu[[kk]], `+`)
  }
  colnames(X) <- fit$indicators
  as.data.frame(X)
}

#' @export
print.fmm_blrt <- function(x, digits = 3, ...) {
  cat("Bootstrapped likelihood ratio test (k vs k - 1)\n")
  tab <- as.data.frame(x)
  tab$T <- round(tab$T, digits)
  tab$p <- round(tab$p, digits)
  print(tab, row.names = FALSE)
  invisible(x)
}
