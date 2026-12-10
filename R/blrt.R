#' Bootstrapped likelihood ratio test for k vs k - 1 classes
#'
#' Parametric bootstrap (McLachlan, 1987; recommended over LMR by Nylund,
#' Asparouhov, & Muthen, 2007): for each tested `k`, `n_boot` datasets are
#' generated from the fitted (k - 1)-class model, both models are refitted on
#' each bootstrap sample, and the observed likelihood ratio statistic
#' `T = 2 * (LL_k - LL_{k-1})` is compared with the bootstrap distribution.
#' The p-value is `(1 + #(T_b >= T_obs)) / (n_used + 1)`.
#'
#' The Lo-Mendell-Rubin test (Lo, Mendell, & Rubin, 2001), an analytic
#' approximation to the distribution of the same statistic, is not
#' provided.
#'
#' @section Local solutions inside the bootstrap:
#' The reference distribution is only valid if both models reach their
#' global maximum in every bootstrap sample. A local solution of the
#' k-class model makes `T_b` too small, which makes the test too liberal.
#' Three things work against this, and what happened is recorded draw by
#' draw. None of them is a guarantee.
#'
#' 1. *Informed starts.* Besides the `starts$n_initial` random starts, the
#'    (k - 1)-class model is started at the values that generated the
#'    sample, and the k-class model next to the (k - 1)-class solution of
#'    that sample (each class split in two; see `nest_from` in
#'    [fit_fmm_single()]). Informed starts can supply the solution, but
#'    they are not counted as replications.
#' 2. *Replication.* In every draw the best loglikelihood of each model
#'    should be reached by at least `starts$min_reps` of the
#'    `starts$n_final` random final-stage starts; a draw in which it is not
#'    is recorded as not replicated. Agreement among a handful of starts
#'    makes a local solution less likely. It does not exclude one: a larger
#'    search can still find a higher loglikelihood in a draw that was
#'    replicated.
#' 3. *Refitting.* A draw whose lack of replication could change the
#'    p-value (see below), or in which `T_b` is negative (impossible at
#'    global maxima, because the models are nested), is refitted with the
#'    number of starts doubled, up to `max_refits` times. The earlier
#'    solution is passed on as a start, so a refit can only raise the
#'    loglikelihood. How much each refit changed the statistic is recorded.
#'
#' Draws that remain unreplicated are kept, and the p-value is reported
#' with two sensitivity values. A k-class fit that is not replicated may
#' have missed a higher loglikelihood, in which case its `T_b` is too
#' small; a (k - 1)-class fit that is not replicated may make `T_b` too
#' large in the same way. The refits give a yardstick for the size of such
#' errors: `refit_gain_max` is the largest change that doubling the starts
#' produced in a bootstrap statistic in any draw of the test (in either
#' model). `p_upper` is the p-value obtained when the statistic of every
#' draw whose k-class fit is not replicated is raised by that amount, and
#' `p_lower` the one obtained when the statistic of every draw whose
#' (k - 1)-class fit is not replicated is lowered by it. These are not
#' bounds on the p-value. A larger search can move a statistic by more than
#' one doubling did, a replicated draw can sit at a local solution as well,
#' and the Monte Carlo error of `n_boot` draws comes on top (its standard
#' error is `sqrt(p (1 - p) / n_boot)`). They show how much the result
#' depends on the unreplicated draws. `n_nonreplicated` and `T_boot_max`,
#' the largest bootstrap statistic found, are reported with them, so that
#' the worst case (every unreplicated draw counted as exceeding the
#' observed statistic) can be judged as well. With `max_refits = 0` no
#' change is observed, and the two values are that worst case. If `p_lower`
#' and `p_upper` lead to different conclusions, a warning says so: increase
#' `starts` or `max_refits`.
#'
#' A draw in which one of the two first fits stops with an error is dropped
#' and counted in `n_failed`. A refit that stops with an error is ignored,
#' and the draw keeps the result it had.
#'
#' @section When the test is not informative:
#' The likelihood ratio compares two maxima. If the observed k-class
#' solution is not a proper one (a variance at its lower bound, a class
#' without members), the observed statistic does not compare two models,
#' and `blrt()` warns. With class-specific residual variances the
#' likelihood of every mixture with two or more classes is unbounded: it
#' grows without limit as a class closes in on a single observation and
#' its residual variances go to zero. What is reported for such a model is
#' the best solution found above the lower bound of the variances. When the
#' data support the classes, that is a proper interior solution; when the
#' model has more classes than the data support, the search ends at the
#' bound instead, in the data and in most bootstrap samples
#' (`n_inadmissible` counts the draws in which the k-class fit was not
#' admissible), and the result depends on the bound and on how long one
#' searches. A test of that k can be based on the specification with equal
#' residual variances, whose likelihood is bounded; this tests the number
#' of classes of a different model, and it is appropriate when equal
#' residual variances are tenable.
#'
#' Bootstrap samples carry the missing-data pattern of the analyzed data,
#' row by row, so the reference distribution refers to the same amount of
#' information as the observed statistic.
#'
#' This is expensive: each bootstrap draw refits two mixture models with
#' the full multistart search. Use `cores` to spread the draws over
#' processes; the result does not depend on the number of cores, because
#' every draw has its own seed.
#'
#' @param run A `fmmflow_run` from [fit_fmm()].
#' @param k Integer vector of class counts to test against `k - 1`. Defaults
#'   to every `k >= 2` in `run` whose `k - 1` neighbour is also present. To
#'   judge a retained k-class model, test both `k` against `k - 1` and
#'   `k + 1` against `k`.
#' @param n_boot Number of bootstrap replicates. The smallest attainable
#'   p-value is `1 / (n_boot + 1)`.
#' @param starts [fmm_starts()] control for the bootstrap fits. The default,
#'   40 initial and 8 final-stage starts, is the one Mplus uses for the
#'   k-class model in its bootstrap test (`LRTSTARTS = 0 0 40 8`); here it
#'   applies to both models. Its `n_final` must be at least its `min_reps`,
#'   otherwise no draw can be replicated. A reported test should be shown
#'   not to change with a larger budget.
#' @param seed Master seed for reproducibility.
#' @param verbose Print progress.
#' @param max_refits How many times a draw may be refitted with a doubled
#'   budget (see above).
#' @param cores Number of processes over which the draws are spread. Needs
#'   the installed package on the workers.
#' @param cl Optional cluster from the parallel package on which fmmflow is
#'   already loaded; overrides `cores`.
#'
#' @return A data frame of class `fmm_blrt` with one row per tested `k`:
#'   `k`, `T` (observed statistic), `p`, `p_lower`, `p_upper` (the two
#'   sensitivity values described above), `n_boot_used`, `n_failed` (draws
#'   dropped because a fit stopped with an error), `n_nonreplicated` (draws
#'   in which at least one of the two models was not replicated),
#'   `n_negative`, `n_refitted` (draws that needed at least one refit),
#'   `n_inadmissible` (draws in which the k-class fit had a variance at its
#'   lower bound or an empty class), `refit_gain_max`, and `T_boot_max`.
#'   The attribute `"draws"` holds one row per bootstrap draw: its seed, the
#'   two loglikelihoods, how many random final-stage starts reached each,
#'   `T`, the gain of the refits in each model (`gain0`, `gain1`, in units
#'   of `T`), and the flags. `attr(x, "draws")` is the record to archive
#'   with a reported test.
#'
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:3, model = "lpa",
#'                starts = fmm_starts(6, 3, seed = 1), verbose = FALSE)
#' res <- blrt(run, k = 2, n_boot = 5, seed = 1,   # tiny n_boot for speed
#'             starts = fmm_starts(4, 3))
#' res
#' head(attr(res, "draws"))
#' }
#' @references
#' Lo, Y., Mendell, N. R., & Rubin, D. B. (2001). Testing the number of
#' components in a normal mixture. *Biometrika, 88*(3), 767-778.
#'
#' McLachlan, G. J. (1987). On bootstrapping the likelihood ratio test
#' statistic for the number of components in a normal mixture. *Applied
#' Statistics, 36*(3), 318-324.
#'
#' Nylund, K. L., Asparouhov, T., & Muthen, B. O. (2007). Deciding on the
#' number of classes in latent class analysis and growth mixture modeling:
#' A Monte Carlo simulation study. *Structural Equation Modeling, 14*(4),
#' 535-569.
#' @export
blrt <- function(run, k = NULL, n_boot = 99L,
                 starts = fmm_starts(n_initial = 40L, n_final = 8L),
                 seed = NULL, verbose = TRUE, max_refits = 1L,
                 cores = 1L, cl = NULL) {
  stopifnot(inherits(run, "fmmflow_run"), inherits(starts, "fmm_starts"))
  ks <- vapply(run$fits, `[[`, integer(1), "k")
  if (is.null(k)) k <- ks[ks >= 2L & (ks - 1L) %in% ks]
  k <- sort(unique(as.integer(k)))
  bad <- k[!(k %in% ks) | !((k - 1L) %in% ks)]
  if (length(bad)) {
    stop("Both k and k - 1 must be present in `run` (missing for k = ",
         paste(bad, collapse = ", "), ").", call. = FALSE)
  }
  n_boot <- as.integer(n_boot)
  max_refits <- as.integer(max_refits)
  if (starts$n_final < starts$min_reps) {
    warning("`starts` has ", starts$n_final, " final-stage start(s) but ",
            "requires ", starts$min_reps, " replications: no bootstrap fit ",
            "can be replicated. Raise `n_final`.", call. = FALSE)
  }
  if (!is.null(seed)) set.seed(seed)

  if (is.null(cl) && cores > 1L) {
    cl <- parallel::makeCluster(as.integer(cores))
    on.exit(parallel::stopCluster(cl), add = TRUE)
    parallel::clusterEvalQ(cl, loadNamespace("fmmflow"))
  }

  tol <- starts$ll_tol / 2  # ll_tol is on the -2 loglikelihood scale
  out <- vector("list", length(k))
  draws <- vector("list", length(k))
  # The seeds of all tested class counts are drawn before the first draw is
  # run. Without a cluster the draws run in this session and set its seed,
  # and the bootstrap samples of the tests that follow must not depend on
  # that: they are the same with and without a cluster.
  seeds <- lapply(k, function(kk) sample.int(1e7L, n_boot))
  for (i in seq_along(k)) {
    kk <- k[i]
    f0 <- run$fits[[paste0("k", kk - 1L)]]
    f1 <- run$fits[[paste0("k", kk)]]
    for (f in list(f0, f1)) {
      if (!isTRUE(f$status$replicated %||% (f$best_ll_replications > 1L))) {
        warning("BLRT k = ", kk, ": the observed ", f$k, "-class solution is ",
                "not replicated, so the observed statistic may be wrong. ",
                "Refit `run` with more starts.", call. = FALSE)
      }
      if (isFALSE(f$status$admissible)) {
        warning("BLRT k = ", kk, ": the observed ", f$k, "-class solution is ",
                "not admissible, so the observed statistic does not compare ",
                "two proper solutions (see ?blrt, \"When the test is not ",
                "informative\").", call. = FALSE)
      }
    }
    t_obs <- 2 * (f1$loglik - f0$loglik)
    ctx <- list(
      k = kk, n_boot = n_boot, seeds = seeds[[i]], t_obs = t_obs,
      indicators = run$indicators, model = run$model, residuals = run$residuals,
      starts = starts, max_refits = max_refits, tol = tol,
      # the generating model: implied moments, and its parameters as a start
      gen = f0[c("k", "mu", "sigma", "weights", "indicators", "n")],
      v0 = OpenMx::omxGetParameters(f0$mxmodel),
      pattern = is.na(as.matrix(f0$data)),
      optimizer = f0$control$optimizer %||% "CSOLNP"
    )
    rows <- if (is.null(cl)) {
      lapply(seq_len(n_boot), function(b) {
        if (verbose && (b == 1L || b %% 10L == 0L)) {
          message(sprintf("BLRT k = %d: bootstrap %d/%d", kk, b, n_boot))
        }
        blrt_draw(b, ctx)
      })
    } else {
      if (verbose) {
        message(sprintf("BLRT k = %d: %d bootstrap draws on %d processes", kk,
                        n_boot, length(cl)))
      }
      parallel::clusterApplyLB(cl, seq_len(n_boot), blrt_draw, ctx = ctx)
    }
    d <- do.call(rbind, rows)
    d <- cbind(k = kk, d)
    used <- is.finite(d$T)
    negative <- used & d$T < -2 * tol
    exceed <- used & d$T >= t_obs
    # How far could an unreplicated statistic be off? The yardstick is the
    # largest change a refit with doubled starts produced in any draw, in
    # either model; without refits there is none, and every unreplicated
    # draw counts (worst case).
    gain <- if (max_refits > 0L) max(c(0, d$gain0[used], d$gain1[used])) else Inf
    # draws whose statistic may be too small (k-class fit not replicated)
    # and draws whose statistic may be too large (k - 1 fit not replicated)
    may_rise <- used & !exceed & !d$replicated1 & d$T + gain >= t_obs
    may_fall <- exceed & !d$replicated0 & d$T - gain < t_obs
    n_used <- sum(used)
    p <- (1 + sum(exceed)) / (n_used + 1)
    p_lower <- (1 + sum(exceed & !may_fall)) / (n_used + 1)
    p_upper <- (1 + sum(exceed) + sum(may_rise)) / (n_used + 1)
    if (sum(!used) > 0.1 * n_boot) {
      warning("BLRT k = ", kk, ": ", sum(!used), "/", n_boot,
              " bootstrap fits failed.", call. = FALSE)
    }
    if ((p_lower <= 0.05) != (p_upper <= 0.05)) {
      warning(sprintf(paste0(
        "BLRT k = %d: %d bootstrap draw(s) were not replicated and are ",
        "within reach of the observed statistic (%.2f): the p-value would ",
        "be between %.3f and %.3f if their statistics moved by the largest ",
        "change a refit produced; increase `starts` or `max_refits`."),
        kk, sum(may_rise | may_fall), t_obs, p_lower, p_upper), call. = FALSE)
    }
    out[[i]] <- data.frame(
      k = kk, T = t_obs, p = p, p_lower = p_lower, p_upper = p_upper,
      n_boot_used = n_used, n_failed = sum(!used),
      n_nonreplicated = sum(used & !d$replicated), n_negative = sum(negative),
      n_refitted = sum(d$refits > 0L, na.rm = TRUE),
      n_inadmissible = sum(used & !d$admissible1),
      refit_gain_max = if (max_refits > 0L) gain else NA_real_,
      T_boot_max = if (n_used) max(d$T[used]) else NA_real_)
    draws[[i]] <- d
  }
  res <- do.call(rbind, out)
  attr(res, "draws") <- do.call(rbind, draws)
  attr(res, "starts") <- starts
  attr(res, "max_refits") <- max_refits
  class(res) <- c("fmm_blrt", "data.frame")
  res
}

# One bootstrap draw: generate, fit both models, refit while a model is not
# replicated or the statistic is negative. Returns a one-row data frame.
blrt_draw <- function(b, ctx) {
  set.seed(ctx$seeds[b])
  dat <- generate_from_fit(ctx$gen, ctx$gen$n, ctx$pattern)
  blank <- data.frame(draw = b, seed = ctx$seeds[b], ll0 = NA_real_,
                      ll1 = NA_real_, T = NA_real_, reps0 = NA_integer_,
                      reps1 = NA_integer_, replicated0 = FALSE,
                      replicated1 = FALSE, replicated = FALSE,
                      admissible0 = NA, admissible1 = NA, refits = 0L,
                      gain0 = NA_real_, gain1 = NA_real_,
                      n_final = NA_integer_, error = NA_character_,
                      stringsAsFactors = FALSE)
  fit_one <- function(kk, st, ...) {
    tryCatch(
      fit_fmm_single(dat, ctx$indicators, k = kk, model = ctx$model,
                     residuals = ctx$residuals, starts = st, sort_by = "none",
                     optimizer = ctx$optimizer, verbose = FALSE,
                     hessian = FALSE, ...),
      error = function(e) conditionMessage(e))
  }
  # A bootstrap fit supplies a loglikelihood and nothing else, so the final
  # pass is not repeated when it does not converge.
  st <- ctx$starts
  st$seed <- ctx$seeds[b]
  st$try_hard <- FALSE
  fit0 <- fit_one(ctx$k - 1L, st, init = list(ctx$v0))
  if (is.character(fit0)) {
    blank$error <- fit0
    return(blank)
  }
  fit1 <- fit_one(ctx$k, st, nest_from = fit0)
  if (is.character(fit1)) {
    blank$error <- fit1
    return(blank)
  }
  first <- c(fit0$loglik, fit1$loglik)
  refits <- 0L
  repeat {
    t_b <- 2 * (fit1$loglik - fit0$loglik)
    negative <- t_b < -2 * ctx$tol
    # Refit only what could move the draw across the observed statistic: a
    # k-class fit that may have missed a higher loglikelihood when the
    # statistic is below it, a (k - 1)-class fit when it is above.
    need0 <- !fit0$status$replicated && t_b >= ctx$t_obs
    need1 <- (!fit1$status$replicated && t_b < ctx$t_obs) || negative
    if (!(need0 || need1) || refits >= ctx$max_refits) break
    refits <- refits + 1L
    st2 <- st
    st2$n_initial <- st$n_initial * 2L^refits
    st2$n_final <- st$n_final * 2L^refits
    st2$seed <- ctx$seeds[b] + refits
    if (need0) {
      new0 <- fit_one(ctx$k - 1L, st2, init = list(
        ctx$v0, OpenMx::omxGetParameters(fit0$mxmodel)))
      if (!is.character(new0) && new0$loglik >= fit0$loglik - ctx$tol) fit0 <- new0
    }
    if (need1) {
      new1 <- fit_one(ctx$k, st2, nest_from = fit0, init = list(
        OpenMx::omxGetParameters(fit1$mxmodel)))
      if (!is.character(new1) && new1$loglik >= fit1$loglik - ctx$tol) fit1 <- new1
    }
  }
  blank$ll0 <- fit0$loglik
  blank$ll1 <- fit1$loglik
  blank$T <- 2 * (fit1$loglik - fit0$loglik)
  blank$reps0 <- fit0$best_ll_replications
  blank$reps1 <- fit1$best_ll_replications
  blank$replicated0 <- fit0$status$replicated
  blank$replicated1 <- fit1$status$replicated
  blank$replicated <- blank$replicated0 && blank$replicated1
  blank$admissible0 <- isTRUE(fit0$status$admissible)
  blank$admissible1 <- isTRUE(fit1$status$admissible)
  blank$refits <- refits
  # what the refits added, in units of the statistic
  blank$gain0 <- max(0, 2 * (fit0$loglik - first[1L]))
  blank$gain1 <- max(0, 2 * (fit1$loglik - first[2L]))
  # random final-stage starts of the k-class fit (the informed ones excluded)
  blank$n_final <- sum(fit1$starts_log$stage == 2L &
                         !(fit1$starts_log$anchor %in% c("nested", "supplied")))
  blank
}

# Draw a dataset from a fitted mixture's implied distribution. `pattern` is
# a logical matrix marking the cells that are missing in the analyzed data;
# the same cells are set to missing in the generated data.
generate_from_fit <- function(fit, n, pattern = NULL) {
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
  if (!is.null(pattern) && any(pattern)) X[pattern] <- NA_real_
  colnames(X) <- fit$indicators
  as.data.frame(X, optional = TRUE)
}

#' @export
print.fmm_blrt <- function(x, digits = 3, ...) {
  cat("Bootstrapped likelihood ratio test (k vs k - 1)\n")
  tab <- as.data.frame(x)
  attr(tab, "draws") <- attr(tab, "starts") <- attr(tab, "max_refits") <- NULL
  for (col in intersect(c("T", "p", "p_lower", "p_upper", "refit_gain_max",
                          "T_boot_max"), names(tab))) {
    tab[[col]] <- round(tab[[col]], digits)
  }
  # two blocks, so that the result fits a console of 80 columns: the test,
  # and the record of the bootstrap draws behind it
  test <- intersect(c("k", "T", "p", "p_lower", "p_upper", "T_boot_max"), names(tab))
  print(tab[test], row.names = FALSE)
  record <- c(k = "k", n_boot_used = "used", n_failed = "failed",
              n_nonreplicated = "not_replicated", n_negative = "negative",
              n_refitted = "refitted", n_inadmissible = "inadmissible",
              refit_gain_max = "refit_gain_max")
  record <- record[names(record) %in% names(tab)]
  if (length(record) > 1L) {
    cat("Bootstrap draws:\n")
    print(stats::setNames(tab[names(record)], unname(record)), row.names = FALSE)
  }
  st <- attr(x, "starts")
  if (!is.null(st)) {
    refits <- attr(x, "max_refits") %||% NA_integer_
    cat(sprintf(paste0(
      "Bootstrap fits: %d/%d random starts; replication required %d times; ",
      "at most %s\nrefit(s) with doubled starts. "),
      st$n_initial, st$n_final, st$min_reps, format(refits)))
    cat(if (isTRUE(refits == 0L)) {
      paste0("p_lower and p_upper: the p-value if every\nunreplicated draw ",
             "fell on the other side of T.\n")
    } else {
      paste0("p_lower and p_upper are sensitivity\nvalues, not bounds: the ",
             "p-value if every unreplicated draw is moved by\nrefit_gain_max, ",
             "the largest change in T that a refit produced. ")
    })
    cat("Per-draw record: attr(x, \"draws\").\n")
  }
  invisible(x)
}
