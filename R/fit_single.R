#' Fit one factor mixture model with multiple random starts
#'
#' Fits a single (preset, k) combination using a two-stage random-starts
#' driver: `starts$n_initial` perturbed starting-value sets are run cheaply,
#' the best `starts$n_final` are polished to full convergence, and standard
#' errors are computed once for the winner. See [fmm_starts()].
#'
#' @param data A data frame containing the indicators.
#' @param indicators Character vector of indicator column names.
#' @param k Number of latent classes.
#' @param model Preset name; see [fmm_presets()].
#' @param residuals `"varying"` (class-specific residual variances, default)
#'   or `"equal"`; honored by the `lpa`, `fma`, and `fmm4` presets.
#' @param starts An [fmm_starts()] control object.
#' @param sort_by How classes are ordered for reporting: by the model-implied
#'   mean of the first indicator (`"intercept"`, default; stable across
#'   label switching), by descending size (`"size"`), or as fitted
#'   (`"none"`).
#' @param na_action `"fiml"` (default; full-information ML on raw data) or
#'   `"listwise"`.
#' @param optimizer OpenMx optimizer to use.
#' @param verbose Print progress messages.
#'
#' @return An object of class `fmmflow_fit`. Key elements: `mxmodel` (the
#'   fitted MxModel), `loglik`, `npar`, `indices` (named vector of fit
#'   measures), `weights` (class proportions), `posterior`, `assignment`,
#'   `estimates` (tidy parameter table with standard errors), `mu`/`sigma`
#'   (model-implied moments per class), `starts_log`, `best_ll_replications`,
#'   and `status`. All reported quantities use the sorted class order;
#'   `mxmodel` keeps the raw estimation order (`class_order` maps between
#'   them).
#'
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 3, model = "fma",
#'                       starts = fmm_starts(8, 2, seed = 1))
#' summary(fit)
#' }
#' @export
fit_fmm_single <- function(data, indicators, k, model = "fma",
                           residuals = c("varying", "equal"),
                           starts = fmm_starts(),
                           sort_by = c("intercept", "size", "none"),
                           na_action = c("fiml", "listwise"),
                           optimizer = c("CSOLNP", "SLSQP", "NPSOL"),
                           verbose = FALSE) {
  stopifnot(inherits(starts, "fmm_starts"))
  residuals <- match.arg(residuals)
  sort_by <- match.arg(sort_by)
  na_action <- match.arg(na_action)
  optimizer <- match.arg(optimizer)
  k <- as.integer(k)
  stopifnot(k >= 1L)
  assert_indicator_names(indicators)
  plan <- preset_plan(model, residuals)

  X <- data[indicators]
  X <- as.data.frame(X)  # tibble-safe; as.data.frame(lapply(...)) would mangle names
  X[] <- lapply(X, as.numeric)
  all_na <- rowSums(!is.na(X)) == 0L
  if (any(all_na)) {
    message("Dropping ", sum(all_na), " row(s) with all indicators missing.")
    X <- X[!all_na, , drop = FALSE]
  }
  if (na_action == "listwise") X <- X[stats::complete.cases(X), , drop = FALSE]
  rownames(X) <- NULL
  n <- nrow(X)
  if (n < 2L) stop("Too few usable rows (", n, ").", call. = FALSE)

  seed <- starts$seed %||% 1L
  set.seed(seed)
  start_seeds <- sample.int(1e7L, starts$n_initial)

  vals <- base_values(X, k, plan, seed)
  skel <- build_mixture_model(X, indicators, k, plan, vals)
  base_pars <- omxGetParameters(skel)
  sds <- vapply(X, function(col) stats::sd(col, na.rm = TRUE), numeric(1))
  scales <- perturbation_scales(names(base_pars), indicators, sds)

  old_opt <- mxOption(NULL, "Default optimizer")
  on.exit(mxOption(NULL, "Default optimizer", old_opt), add = TRUE)
  mxOption(NULL, "Default optimizer", optimizer)

  run_from <- function(values, stage) {
    m <- omxSetParameters(skel, labels = names(values), values = unname(values))
    m <- apply_stage_options(m, stage, starts$iter_initial)
    t0 <- proc.time()[[3L]]
    fit <- tryCatch(mxRun(m, silent = TRUE, suppressWarnings = TRUE),
                    error = function(e) e)
    secs <- proc.time()[[3L]] - t0
    if (inherits(fit, "error")) {
      return(list(ok = FALSE, m2ll = Inf, code = NA_real_, pars = NULL,
                  secs = secs, error = conditionMessage(fit), fit = NULL))
    }
    m2ll <- fit$output$Minus2LogLikelihood
    list(ok = is.finite(m2ll), m2ll = m2ll,
         code = fit$output$status$code %||% NA_real_,
         pars = omxGetParameters(fit), secs = secs, error = NA_character_,
         fit = fit)
  }

  if (verbose) {
    message(sprintf("[%s k=%d] stage 1: %d starts", plan$model, k,
                    starts$n_initial))
  }
  stage1 <- vector("list", starts$n_initial)
  for (s in seq_len(starts$n_initial)) {
    values <- if (s == 1L) {
      base_pars
    } else {
      set.seed(start_seeds[s])
      # Anchor rotation (k >= 2): half exemplar, then uniform / k-means.
      # Exemplar anchors are empirically the most productive at reaching
      # global basins with overlapping or wide-variance classes.
      anchor <- if (k == 1L) {
        base_pars
      } else if (s %% 2L == 1L) {
        exemplar_values(base_pars, X, k, indicators, plan)
      } else if (s %% 4L == 0L) {
        uniform_values(base_pars, X, k, indicators, plan)
      } else {
        base_pars
      }
      make_start_values(anchor, scales, starts$perturb)
    }
    res <- run_from(values, stage = 1L)
    res$fit <- NULL  # keep memory flat; stage 2 restarts from parameters
    stage1[[s]] <- res
  }

  ord <- order(vapply(stage1, `[[`, numeric(1), "m2ll"))
  finite1 <- ord[is.finite(vapply(stage1, `[[`, numeric(1), "m2ll"))[ord]]
  if (!length(finite1)) {
    errs <- unique(stats::na.omit(vapply(stage1, `[[`, character(1), "error")))
    stop("All ", starts$n_initial, " stage-1 starts failed for ", plan$model,
         " with k = ", k, ".",
         if (length(errs)) paste0(" First error: ", errs[[1L]]) else "",
         call. = FALSE)
  }
  polish_idx <- finite1[seq_len(min(starts$n_final, length(finite1)))]

  if (verbose) {
    message(sprintf("[%s k=%d] stage 2: polishing %d solution(s)", plan$model,
                    k, length(polish_idx)))
  }
  stage2 <- lapply(polish_idx, function(s) run_from(stage1[[s]]$pars, stage = 2L))
  for (i in seq_along(stage2)) stage2[[i]]$fit <- NULL

  m2ll2 <- vapply(stage2, `[[`, numeric(1), "m2ll")
  code2 <- vapply(stage2, `[[`, numeric(1), "code")
  ok2 <- vapply(code2, mx_status_ok, logical(1)) & is.finite(m2ll2)

  status_ok <- TRUE
  status_note <- NA_character_
  if (any(ok2)) {
    winner_idx <- which(ok2)[which.min(m2ll2[ok2])]
    winner_pars <- stage2[[winner_idx]]$pars
  } else {
    winner_idx <- which.min(m2ll2)
    winner_pars <- stage2[[winner_idx]]$pars
    if (starts$try_hard) {
      if (verbose) message(sprintf("[%s k=%d] no clean convergence; mxTryHard",
                                   plan$model, k))
      m <- omxSetParameters(skel, labels = names(winner_pars),
                            values = unname(winner_pars))
      m <- apply_stage_options(m, stage = 2L, starts$iter_initial)
      log_sink <- utils::capture.output(
        th <- tryCatch(suppressMessages(suppressWarnings(
          mxTryHard(m, extraTries = 10L, intervals = FALSE))),
          error = function(e) NULL)
      )
      if (!is.null(th) && is.finite(th$output$Minus2LogLikelihood %||% Inf) &&
          (th$output$Minus2LogLikelihood <= min(m2ll2, na.rm = TRUE) + 1e-6 ||
           mx_status_ok(th$output$status$code))) {
        winner_pars <- omxGetParameters(th)
      }
    }
  }

  # Final pass: single run from the winning solution with SEs and Hessian.
  final <- run_from(winner_pars, stage = 3L)
  if (is.null(final$fit)) {
    # SE pass failed outright; refit without Hessian so the model is usable.
    final <- run_from(winner_pars, stage = 2L)
    status_note <- "standard-error pass failed; SEs unavailable"
  }
  if (is.null(final$fit)) {
    stop("Final estimation pass failed for ", plan$model, " with k = ", k, ".",
         call. = FALSE)
  }
  fit <- final$fit
  m2ll_best <- final$m2ll
  status_code <- final$code
  status_ok <- mx_status_ok(status_code)
  if (!status_ok && is.na(status_note)) status_note <- mx_status_text(status_code)

  best_reps <- sum(is.finite(m2ll2) & abs(m2ll2 - min(c(m2ll2, m2ll_best),
                                                      na.rm = TRUE)) <= starts$ll_tol)
  if (best_reps <= 1L && starts$n_initial > 1L) {
    status_note <- paste(stats::na.omit(c(status_note,
      "best loglikelihood not replicated; consider more starts")),
      collapse = "; ")
    if (!nzchar(status_note)) status_note <- NA_character_
  }

  starts_log <- data.frame(
    stage = c(rep(1L, length(stage1)), rep(2L, length(stage2)), 3L),
    start = c(seq_along(stage1), polish_idx, NA_integer_),
    seed = c(ifelse(seq_along(stage1) == 1L, NA_integer_, start_seeds),
             rep(NA_integer_, length(stage2) + 1L)),
    minus2ll = c(vapply(stage1, `[[`, numeric(1), "m2ll"), m2ll2, final$m2ll),
    status = c(vapply(stage1, `[[`, numeric(1), "code"), code2, final$code),
    seconds = round(c(vapply(stage1, `[[`, numeric(1), "secs"),
                      vapply(stage2, `[[`, numeric(1), "secs"), final$secs), 3)
  )

  build_fmmflow_fit(fit, X, indicators, k, plan, starts_log, best_reps,
                    list(code = status_code, reason = mx_status_text(status_code),
                         ok = status_ok, note = status_note),
                    sort_by, n)
}

# Extraction of everything downstream code needs, so consumers of a
# fmmflow_fit never have to touch OpenMx again.
build_fmmflow_fit <- function(fit, X, indicators, k, plan, starts_log,
                              best_reps, status, sort_by, n) {
  prefix <- function(ci, what) {
    if (k == 1L) what else paste0("class", ci, ".", what)
  }
  mu <- lapply(seq_len(k), function(ci) {
    as.numeric(mxEvalByName(prefix(ci, "expMean"), fit, compute = TRUE))
  })
  sigma <- lapply(seq_len(k), function(ci) {
    S <- mxEvalByName(prefix(ci, "expCov"), fit, compute = TRUE)
    S <- (S + t(S)) / 2
    dimnames(S) <- list(indicators, indicators)
    S
  })
  pi_hat <- if (k == 1L) {
    1
  } else {
    softmax(as.numeric(mxEvalByName("weights", fit, compute = TRUE)))
  }

  post <- posterior_matrix(mu, sigma, pi_hat, X)
  m2ll_model <- fit$output$Minus2LogLikelihood
  m2ll_recon <- -2 * sum(post$loglik_rows)
  ll_mismatch <- abs(m2ll_recon - m2ll_model) > 1e-4 * max(1, abs(m2ll_model))
  if (ll_mismatch) {
    warning("Reconstructed -2LL (", round(m2ll_recon, 4),
            ") does not match the optimizer value (", round(m2ll_model, 4),
            "); posterior probabilities may be unreliable.", call. = FALSE)
  }

  perm <- switch(sort_by,
    intercept = order(vapply(mu, `[`, numeric(1), 1L)),
    size = order(pi_hat, decreasing = TRUE),
    none = seq_len(k)
  )
  mu <- mu[perm]
  sigma <- sigma[perm]
  pi_hat <- pi_hat[perm]
  posterior <- post$posterior[, perm, drop = FALSE]
  colnames(posterior) <- paste0("class", seq_len(k))
  assignment <- max.col(posterior, ties.method = "first")

  pars <- omxGetParameters(fit)
  ses <- fit$output$standardErrors
  se_vec <- rep(NA_real_, length(pars))
  if (!is.null(ses)) {
    se_vec <- as.numeric(ses[match(names(pars), rownames(ses)), 1L])
  }
  info <- parse_labels(names(pars), indicators)
  info$class_reported <- ifelse(is.na(info$class), NA_integer_,
                                match(info$class, perm))
  estimates <- data.frame(
    label = names(pars),
    matrix = info$matrix,
    indicator = info$indicator,
    class = info$class_reported,
    estimate = as.numeric(pars),
    se = se_vec,
    stringsAsFactors = FALSE
  )
  estimates <- estimates[order(estimates$matrix, estimates$class,
                               match(estimates$indicator, indicators)), ]
  rownames(estimates) <- NULL

  npar <- length(pars)
  loglik <- -m2ll_model / 2
  ent <- entropy_stats(posterior)
  app <- avg_posteriors(posterior, assignment)
  indices <- c(
    ic_from_ll(loglik, npar, n),
    entropy = ent$entropy,
    entropy_raw = ent$entropy_raw,
    smallest_class_pct = if (k == 1L) 100 else 100 * min(tabulate(assignment, k)) / n,
    smallest_class_prop_pct = 100 * min(pi_hat),
    min_avg_pp = if (k == 1L) NA_real_ else min(app, na.rm = TRUE)
  )

  structure(list(
    mxmodel = fit,
    k = k, model = plan$model, residuals = plan$residuals,
    indicators = indicators, n = n,
    data = X,
    loglik = loglik, npar = npar,
    status = status,
    starts_log = starts_log,
    best_ll_replications = best_reps,
    class_order = perm,
    weights = pi_hat,
    mu = mu, sigma = sigma,
    posterior = posterior,
    assignment = assignment,
    avg_posterior = app,
    estimates = estimates,
    indices = indices
  ), class = "fmmflow_fit")
}
