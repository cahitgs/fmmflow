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
#' @param nest_from Optional `fmmflow_fit` of the same preset with `k - 1`
#'   classes. When given, the search also starts from that solution with
#'   each of its classes split in two (see Details). [fit_fmm()] passes it
#'   automatically when consecutive class counts are fitted.
#' @param init Optional list of additional starting-value vectors, named by
#'   the model's internal parameter labels. For use by [blrt()].
#' @param hessian If `FALSE`, the final pass optimizes without computing the
#'   Hessian: the loglikelihood, estimates, and classification are as
#'   usual, but there are no standard errors, and admissibility is judged
#'   without the information matrix. [blrt()] uses this for its bootstrap
#'   refits, which need the loglikelihood only.
#'
#' @return An object of class `fmmflow_fit`. Key elements: `mxmodel` (the
#'   fitted MxModel), `loglik`, `npar`, `indices` (named vector of fit
#'   measures), `weights` (class proportions), `class_counts` (observations
#'   per class under modal assignment), `posterior`, `assignment`,
#'   `estimates` (tidy parameter table with standard errors), `mu`/`sigma`
#'   (model-implied moments per class), `starts_log`, `best_ll_replications`,
#'   `status`, `diagnostics`, `vcov`, and `scaling`. All reported quantities
#'   use the sorted
#'   class order and the indicator names given in `indicators`; parameter
#'   labels in `estimates` carry the reported class number. `mxmodel` keeps
#'   the raw estimation order (`class_order` maps between them) and the
#'   internal variable names `v1`, `v2`, ... under which the model is
#'   fitted, so that any column name can be used for an indicator.
#'
#'   `status` separates three questions. `converged`: the final optimizer
#'   pass ended with OpenMx status 0 or 1 (`reason` gives the status in
#'   words) and the reported point passes a first-order check with the
#'   analytic gradient (see Details). `replicated`: at least
#'   `starts$min_reps` random final-stage starts reached the best
#'   loglikelihood. `admissible`: the solution is a proper interior one,
#'   with no variance parameter at its lower bound, members in every class,
#'   and a positive-definite information matrix. `diagnostics` holds the
#'   evidence: the parameters at a bound, the largest absolute gradient
#'   (loglikelihood scale, parameters at a bound excluded), `ll_gain` (the
#'   amount by which a Newton step would raise the loglikelihood), whether
#'   the observed information matrix is positive definite, its condition
#'   number (the ratio of its largest to its smallest eigenvalue), and
#'   `scores_pd` (whether the outer-product matrix of the scores is
#'   nonsingular; see Details). A very large condition number means that
#'   some parameters are barely identified; it is noted when it exceeds one
#'   million. A model whose estimation stopped with an error returns no
#'   object at all.
#'
#' @details
#' Which solution is reported. The reported solution is the final-stage
#' start with the highest loglikelihood, whatever the status of its run;
#' among starts that reach that value (within `starts$ll_tol`), one whose
#' run converged is preferred. The final pass starts the optimizer at that
#' solution. Convergence, replication, and admissibility are then judged
#' separately (see the value section); none of them enters the choice of
#' the solution.
#'
#' Convergence. The optimizer differentiates the loglikelihood numerically,
#' so its status code is checked against the gradient computed in closed
#' form. With gradient `g` and observed information `A`, one Newton step
#' from the reported point would raise the loglikelihood by about
#' `g' inv(A) g / 2` (parameters at a bound left out). The pass counts as
#' converged when its status is 0 or 1 and this gain is below
#' `starts$ll_tol / 2`, the tolerance used for replication in
#' loglikelihood units. A pass that fails either test is repeated from its
#' end point, at most twice (`try_hard` in [fmm_starts()]), and the result
#' of the last pass is the one reported. Without the information matrix
#' (`hessian = FALSE`, or a matrix that is not positive definite) the
#' status code alone decides.
#'
#' Replication. The final stage runs the best `starts$n_final` random
#' starts to convergence, and the replication count is the number of them
#' that end at the best loglikelihood. Starts that are not random (those
#' placed next to the solution of the smaller model, see below, and those
#' supplied through `init`) are run in addition; they can supply the
#' reported solution, but they are not counted, because they are not
#' independent attempts.
#'
#' Standard errors. `estimates` holds two columns. `se` is the
#' maximum-likelihood standard error, from the inverse of the observed
#' information matrix. That matrix is obtained by differentiating the
#' gradient of the loglikelihood numerically; the gradient itself, and the
#' casewise scores it is the sum of, are computed in closed form.
#' `se_robust` is the robust (sandwich) standard error, which combines the
#' information matrix with the outer products of the casewise scores; it is
#' the estimator reported by Mplus under `ESTIMATOR = MLR`. The two share
#' the same point estimates and loglikelihood. The sandwich corrects the
#' standard errors for a model that does not hold exactly; it does not
#' correct the estimates, so it does not make the analysis robust to
#' within-class distributions that are far from normal. `scaling` is the
#' scaling correction factor of the loglikelihood, 1 under correct
#' specification. Both covariance matrices are available through `vcov()`,
#' in the order of `coef()`. Neither is trustworthy when the solution is
#' not admissible, in particular when a parameter is at a bound. When a
#' class has too few members to estimate its own parameters, the
#' outer-product matrix of the scores is singular and the sandwich gives
#' standard errors of zero for that class. `diagnostics$scores_pd` is then
#' `FALSE`, a note says so, and a robust standard error of zero is reported
#' as missing (Mplus warns of the same condition).
#'
#' Nested starts. A k-class model contains the (k - 1)-class solution on
#' the boundary of its parameter space. With `nest_from`, the search
#' therefore includes starts placed next to that solution: each class of
#' the smaller model is split into two halves, once separated in level and
#' once in shape (for `fmm1` and `fmm2`, along the factor). These starts
#' are added to the `starts$n_initial` random ones and are marked
#' `"nested"` in `starts_log`; no random numbers are drawn for them.
#'
#' Identification. The scale of the factor is set by fixing its variance to
#' 1 (in class 1 only for `fmm2`, whose other classes have free factor
#' variances); its location is set by fixing the factor mean to 0 in every
#' class when intercepts are class-specific, and in class 1 when they are
#' invariant (`fmm1`, `fmm2`). The sign of the factor is not identified by
#' these constraints: the reported orientation is the one in which the
#' loadings sum to a positive number, fixed after the search and before the
#' final pass (class by class for `fmm4`). Equality across classes is
#' imposed by giving the parameters concerned one shared label, so they are
#' a single free parameter. Residual variances are bounded below at 1e-4
#' and free factor variances at 1e-6; an estimate at a bound makes the
#' solution inadmissible.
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
                           verbose = FALSE, nest_from = NULL, init = NULL,
                           hessian = TRUE) {
  stopifnot(inherits(starts, "fmm_starts"))
  residuals <- match.arg(residuals)
  sort_by <- match.arg(sort_by)
  na_action <- match.arg(na_action)
  optimizer <- match.arg(optimizer)
  k <- as.integer(k)
  stopifnot(k >= 1L)
  assert_indicator_names(indicators)
  absent <- setdiff(indicators, names(data))
  if (length(absent)) {
    stop("Indicator(s) not found in `data`: ", paste(absent, collapse = ", "),
         call. = FALSE)
  }
  plan <- preset_plan(model, residuals)

  X <- data[indicators]
  X <- as.data.frame(X)  # tibble-safe; as.data.frame(lapply(...)) would mangle names
  X[] <- lapply(X, as.numeric)
  # Fit under internal variable names (see assert_indicator_names()); the
  # user's names come back when the fitted object is assembled.
  user_names <- indicators
  indicators <- internal_names(length(user_names))
  names(X) <- indicators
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
  # All starting values are generated before any of them is run, each from
  # its own seed, so a start does not depend on the ones before it.
  start_values <- vector("list", starts$n_initial)
  anchors <- rep("base", starts$n_initial)
  start_values[[1L]] <- base_pars
  for (s in seq_len(starts$n_initial)[-1L]) {
    set.seed(start_seeds[s])
    # Anchor rotation (k >= 2): half exemplar, then uniform / k-means.
    # Exemplar anchors are empirically the most productive at reaching
    # global basins with overlapping or wide-variance classes.
    anchor <- if (k == 1L) {
      base_pars
    } else if (s %% 2L == 1L) {
      anchors[s] <- "exemplar"
      exemplar_values(base_pars, X, k, indicators, plan)
    } else if (s %% 4L == 0L) {
      anchors[s] <- "uniform"
      uniform_values(base_pars, X, k, indicators, plan)
    } else {
      anchors[s] <- "kmeans"
      base_pars
    }
    start_values[[s]] <- make_start_values(anchor, scales, starts$perturb)
  }
  # Starts that are not random: next to the (k - 1)-class solution, and any
  # supplied by the caller.
  if (!is.null(nest_from)) {
    stopifnot(inherits(nest_from, "fmmflow_fit"))
    if (nest_from$k != k - 1L || nest_from$model != plan$model ||
        nest_from$residuals != plan$residuals ||
        length(nest_from$indicators) != length(indicators)) {
      stop("`nest_from` must be a fit of the same preset and indicators with ",
           k - 1L, " class(es).", call. = FALSE)
    }
    nested <- nested_starts(nest_from, base_pars, k, plan, indicators)
    start_values <- c(start_values, nested)
    anchors <- c(anchors, rep("nested", length(nested)))
  }
  for (v in init) {
    values <- base_pars
    common <- intersect(names(v), names(values))
    values[common] <- v[common]
    start_values <- c(start_values, list(values))
    anchors <- c(anchors, "supplied")
  }

  # The search. Either engine returns, for every start, -2 loglikelihood,
  # a status code (0 = converged, 4 = iteration ceiling), and the parameter
  # vector reached.
  engine <- search_engine(starts$stage1 %||% "optimizer", plan)
  if (engine == "em") {
    map <- par_map(names(base_pars), k, indicators)
    em_data <- loglik_data(X)
    em_from <- function(values, max_iter, accelerate = FALSE) {
      t0 <- proc.time()[[3L]]
      r <- tryCatch(
        if (accelerate) {
          em_run_accelerated(par_from_vector(values, map), em_data, plan,
                             max_iter, map, base_pars)
        } else {
          em_run(par_from_vector(values, map), em_data, plan, max_iter)
        },
        error = function(e) e)
      secs <- proc.time()[[3L]] - t0
      if (inherits(r, "error") || !is.finite(r$ll)) {
        return(list(ok = FALSE, m2ll = Inf, code = NA_real_, pars = NULL,
                    secs = secs, iter = NA_integer_,
                    error = if (inherits(r, "error")) conditionMessage(r)
                            else "EM run degenerated (a class emptied)"))
      }
      list(ok = TRUE, m2ll = -2 * r$ll, code = if (r$converged) 0 else 4,
           pars = vector_from_par(r$par, map, base_pars), secs = secs,
           iter = r$iter, error = NA_character_)
    }
    stage1 <- lapply(start_values, em_from, max_iter = starts$em_iter)
  } else {
    stage1 <- lapply(start_values, function(values) {
      res <- run_from(values, stage = 1L)
      res$fit <- NULL  # keep memory flat; stage 2 restarts from parameters
      res$iter <- NA_integer_
      res
    })
  }

  ord <- order(vapply(stage1, `[[`, numeric(1), "m2ll"))
  finite1 <- ord[is.finite(vapply(stage1, `[[`, numeric(1), "m2ll"))[ord]]
  if (!length(finite1)) {
    errs <- unique(stats::na.omit(vapply(stage1, `[[`, character(1), "error")))
    stop("All ", length(stage1), " stage-1 starts failed for ", plan$model,
         " with k = ", k, ".",
         if (length(errs)) paste0(" First error: ", errs[[1L]]) else "",
         call. = FALSE)
  }
  # The final stage takes the best `n_final` random starts. Starts that are
  # not random (next to the solution of the smaller model, or supplied by
  # the caller) go to the final stage in addition: they help to find the
  # highest loglikelihood, but they neither take the place of a random start
  # nor count toward replication, which is meant to be the agreement of
  # independent starts.
  random_start <- !(anchors %in% c("nested", "supplied"))
  random1 <- finite1[random_start[finite1]]
  informed1 <- finite1[!random_start[finite1]]
  polish_idx <- c(random1[seq_len(min(starts$n_final, length(random1)))], informed1)

  if (verbose) {
    message(sprintf("[%s k=%d] stage 2: polishing %d solution(s)", plan$model,
                    k, length(polish_idx)))
  }
  stage2 <- lapply(polish_idx, function(s) {
    if (engine == "em") {
      res <- em_from(stage1[[s]]$pars, starts$em_max_iter, accelerate = TRUE)
      if (res$ok && res$code == 0) return(res)
      # EM has not converged within its ceiling: the optimizer finishes
      fin <- run_from(if (res$ok) res$pars else stage1[[s]]$pars, stage = 2L)
      fin$fit <- NULL
      fin$iter <- res$iter
      if (!res$ok || (fin$ok && fin$m2ll <= res$m2ll)) fin else res
    } else {
      res <- run_from(stage1[[s]]$pars, stage = 2L)
      res$fit <- NULL
      res$iter <- NA_integer_
      res
    }
  })

  m2ll2 <- vapply(stage2, `[[`, numeric(1), "m2ll")
  code2 <- vapply(stage2, `[[`, numeric(1), "code")
  ok2 <- vapply(code2, mx_status_ok, logical(1)) & is.finite(m2ll2)
  if (!any(is.finite(m2ll2))) {
    stop("All ", length(stage2), " final-stage starts failed for ", plan$model,
         " with k = ", k, ".", call. = FALSE)
  }

  # The winner is the final-stage start with the highest loglikelihood,
  # whatever the status of its run: convergence is a separate question and
  # is answered by the final pass. Among starts that reach the best value
  # (within the replication tolerance) one whose run converged is preferred.
  status_ok <- TRUE
  status_note <- NA_character_
  tied <- which(m2ll2 <= min(m2ll2) + starts$ll_tol)
  if (any(ok2[tied])) tied <- tied[ok2[tied]]
  winner_idx <- tied[which.min(m2ll2[tied])]
  winner_pars <- stage2[[winner_idx]]$pars

  # Fix the orientation of the factor before the final pass. Reflecting the
  # factor leaves the likelihood unchanged, so the reflected point is the
  # same optimum; starting the final pass there makes the reported
  # estimates, standard errors, and Hessian refer to one orientation.
  winner_pars <- orient_factor(winner_pars, plan, indicators)

  # Final pass: the optimizer, started at the winning solution. The Hessian
  # is not taken from this pass; it is computed afterwards from the analytic
  # scores (fit_vcov()), which is both faster and more accurate.
  #
  # A status code of 0 or 1 is the optimizer's own verdict, reached with
  # numerical derivatives. It is checked against the analytic gradient: the
  # pass counts as converged only if a Newton step from its end point would
  # raise the loglikelihood by less than the replication tolerance
  # (newton_gain()). A pass that fails either test is repeated from its end
  # point, at most twice (`try_hard`); a repeat is kept unless it loses
  # loglikelihood.
  lbound <- omxGetParameters(skel, fetch = "lbound")
  gain_tol <- starts$ll_tol / 2          # ll_tol is on the -2 loglikelihood scale
  first_order <- function(res) {
    if (!hessian) return(list(vc = NULL, gain = NA_real_))
    vc <- fit_vcov(res$pars, X, indicators, plan, k)
    list(vc = vc, gain = newton_gain(vc, at_lower_bound(res$pars, lbound)))
  }
  final <- run_from(winner_pars, stage = 2L)
  if (is.null(final$fit)) {
    stop("Final estimation pass failed for ", plan$model, " with k = ", k, ".",
         call. = FALSE)
  }
  check <- first_order(final)
  repeats <- 0L
  while (starts$try_hard && repeats < 2L &&
         (!mx_status_ok(final$code) || isTRUE(check$gain > gain_tol))) {
    repeats <- repeats + 1L
    if (verbose) {
      message(sprintf(paste("[%s k=%d] final pass not converged (status %s,",
                            "Newton gain %s); repeat %d"),
                      plan$model, k, format(final$code),
                      formatC(check$gain, format = "g", digits = 2), repeats))
    }
    again <- run_from(final$pars, stage = 2L)
    if (is.null(again$fit) ||
        !isTRUE(again$m2ll <= final$m2ll + starts$ll_tol)) break
    again$secs <- again$secs + final$secs
    final <- again
    check <- first_order(final)
  }
  fit <- final$fit
  m2ll_best <- final$m2ll
  status_code <- final$code
  status_ok <- mx_status_ok(status_code)
  if (!status_ok && is.na(status_note)) status_note <- mx_status_text(status_code)

  # Replication: how many random final-stage starts reached the best -2LL
  # (within ll_tol). This is a separate question from convergence of the
  # final pass. Starts placed next to the solution of the smaller model and
  # supplied starts are not counted (see above).
  random2 <- random_start[polish_idx]
  best_reps <- sum(random2 & is.finite(m2ll2) &
                     abs(m2ll2 - min(c(m2ll2, m2ll_best), na.rm = TRUE)) <= starts$ll_tol)
  replicated <- best_reps >= starts$min_reps
  if (!replicated && starts$n_initial > 1L) {
    rep_note <- if (best_reps <= 1L) {
      "best loglikelihood not replicated; consider more starts"
    } else {
      sprintf(paste("best loglikelihood replicated only %d time(s), fewer",
                    "than the %d required; consider more starts"),
              best_reps, starts$min_reps)
    }
    status_note <- paste(stats::na.omit(c(status_note, rep_note)), collapse = "; ")
    if (!nzchar(status_note)) status_note <- NA_character_
  }

  starts_log <- data.frame(
    stage = c(rep(1L, length(stage1)), rep(2L, length(stage2)), 3L),
    start = c(seq_along(stage1), polish_idx, NA_integer_),
    seed = c(NA_integer_, start_seeds[-1L],
             rep(NA_integer_, length(stage1) - starts$n_initial),
             rep(NA_integer_, length(stage2) + 1L)),
    anchor = c(anchors, anchors[polish_idx], NA_character_),
    iterations = c(vapply(stage1, function(z) as.integer(z$iter), integer(1)),
                   vapply(stage2, function(z) as.integer(z$iter), integer(1)),
                   NA_integer_),
    minus2ll = c(vapply(stage1, `[[`, numeric(1), "m2ll"), m2ll2, final$m2ll),
    status = c(vapply(stage1, `[[`, numeric(1), "code"), code2, final$code),
    seconds = round(c(vapply(stage1, `[[`, numeric(1), "secs"),
                      vapply(stage2, `[[`, numeric(1), "secs"), final$secs), 3)
  )

  build_fmmflow_fit(fit, X, indicators, k, plan, starts_log, best_reps,
                    list(code = status_code, reason = mx_status_text(status_code),
                         ok = status_ok, note = status_note,
                         replicated = replicated, min_reps = starts$min_reps),
                    sort_by, n,
                    control = list(optimizer = optimizer, starts = starts,
                                   na_action = na_action, engine = engine,
                                   hessian = hessian),
                    user_names = user_names, vc = check$vc)
}

# Extraction of everything downstream code needs, so consumers of a
# fmmflow_fit never have to touch OpenMx again. `vc` is the result of
# fit_vcov() at the estimates when the caller has computed it already.
build_fmmflow_fit <- function(fit, X, indicators, k, plan, starts_log,
                              best_reps, status, sort_by, n, control = NULL,
                              user_names = indicators, vc = NULL) {
  prefix <- function(ci, what) {
    if (k == 1L) what else paste0("class", ci, ".", what)
  }
  mu <- lapply(seq_len(k), function(ci) {
    as.numeric(mxEvalByName(prefix(ci, "expMean"), fit, compute = TRUE))
  })
  sigma <- lapply(seq_len(k), function(ci) {
    S <- mxEvalByName(prefix(ci, "expCov"), fit, compute = TRUE)
    S <- (S + t(S)) / 2
    dimnames(S) <- list(user_names, user_names)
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
  info <- parse_labels(names(pars), indicators)
  info$class_reported <- ifelse(is.na(info$class), NA_integer_,
                                match(info$class, perm))
  # Report under the user's indicator names and the reported class numbers;
  # the fitted MxModel keeps its internal names and estimation order.
  info$indicator <- user_names[match(info$indicator, indicators)]
  labels <- display_labels(info, info$indicator)
  # Gradient, observed information, and two sets of standard errors:
  # maximum likelihood (inverse observed information) and robust (sandwich).
  want_hessian <- !isFALSE(control$hessian)
  if (is.null(vc) && want_hessian) vc <- fit_vcov(pars, X, indicators, plan, k)
  if (is.null(vc)) {
    na <- matrix(NA_real_, length(pars), length(pars))
    vc <- list(ml = na, robust = na, scaling = NA_real_, gradient = NULL,
               information = NULL, hessian_pd = NA, scores_pd = NA,
               condition_number = NA_real_)
  }
  se_vec <- as.numeric(suppressWarnings(sqrt(diag(vc$ml))))
  se_robust <- suppressWarnings(sqrt(diag(vc$robust)))
  # A sandwich variance of zero is not a standard error: the scores carry no
  # information about that parameter (see fit_vcov()). It is not reported.
  if (isFALSE(vc$scores_pd)) {
    se_robust[diag(vc$robust) < 1e-8 * diag(vc$ml)] <- NA_real_
  }
  estimates <- data.frame(
    label = labels,
    matrix = info$matrix,
    indicator = info$indicator,
    class = info$class_reported,
    estimate = as.numeric(pars),
    se = se_vec,
    se_robust = as.numeric(se_robust),
    stringsAsFactors = FALSE
  )
  # Convergence and admissibility are judged on the fitted solution itself
  # and are reported separately from each other and from replication. A
  # pass that the optimizer calls converged still fails the test when the
  # analytic gradient says that the loglikelihood can rise by more than the
  # replication tolerance (see newton_gain()).
  class_n <- tabulate(assignment, k)
  diagnostics <- fit_diagnostics(fit, pars, info, se_vec, pi_hat, class_n,
                                 labels, vc, hessian = want_hessian)
  gain_tol <- (control$starts$ll_tol %||% 1e-3) / 2
  first_order_failed <- isTRUE(diagnostics$ll_gain > gain_tol)
  status$converged <- isTRUE(status$ok) && !first_order_failed
  status$admissible <- diagnostics$admissible
  notes <- c(stats::na.omit(status$note %||% NA_character_),
             if (isTRUE(status$ok) && first_order_failed) sprintf(paste(
               "first-order conditions not met at the reported solution",
               "(a Newton step would raise the loglikelihood by about %s)"),
               formatC(diagnostics$ll_gain, format = "g", digits = 2)),
             diagnostics$notes)
  status$note <- if (length(notes)) paste(notes, collapse = "; ") else NA_character_

  # One order for the estimates and for the two covariance matrices, so
  # that coef() and vcov() correspond position by position.
  ord_est <- order(estimates$matrix, estimates$class,
                   match(estimates$indicator, user_names))
  estimates <- estimates[ord_est, ]
  rownames(estimates) <- NULL
  vc$ml <- vc$ml[ord_est, ord_est, drop = FALSE]
  vc$robust <- vc$robust[ord_est, ord_est, drop = FALSE]
  dimnames(vc$ml) <- dimnames(vc$robust) <- list(estimates$label, estimates$label)

  npar <- length(pars)
  loglik <- -m2ll_model / 2
  ent <- entropy_stats(posterior)
  app <- avg_posteriors(posterior, assignment)
  indices <- c(
    ic_from_ll(loglik, npar, n),
    entropy = ent$entropy,
    entropy_raw = ent$entropy_raw,
    smallest_class_pct = if (k == 1L) 100 else 100 * min(class_n) / n,
    smallest_class_n = min(class_n),
    smallest_class_prop_pct = 100 * min(pi_hat),
    min_avg_pp = if (k == 1L) NA_real_ else min(app, na.rm = TRUE)
  )

  structure(list(
    mxmodel = fit,
    k = k, model = plan$model, residuals = plan$residuals,
    indicators = user_names, n = n,
    data = stats::setNames(X, user_names),
    loglik = loglik, npar = npar,
    status = status,
    diagnostics = diagnostics,
    control = control,
    starts_log = starts_log,
    best_ll_replications = best_reps,
    class_order = perm,
    weights = pi_hat,
    class_counts = class_n,
    mu = mu, sigma = sigma,
    posterior = posterior,
    assignment = assignment,
    avg_posterior = app,
    estimates = estimates,
    vcov = list(ml = vc$ml, robust = vc$robust),
    scaling = vc$scaling,
    indices = indices
  ), class = "fmmflow_fit")
}

# Diagnostics of a fitted solution.
#
# A solution is called admissible when it is an interior point that defines a
# proper model: no variance parameter sits at its lower bound, every class
# has members, and the observed information matrix is positive definite, so
# that standard errors exist. The gradient and the information matrix come
# from the analytic scores at the estimates (`vc`, from fit_vcov()); the
# gradient is reported for the parameters that are not at a bound, on the
# loglikelihood scale, together with the amount by which a Newton step would
# raise the loglikelihood (`ll_gain`, see newton_gain()), which is what the
# convergence flag uses. A very large condition number means that some
# direction in the parameter space is barely identified. `scores_pd` is
# FALSE when the outer-product matrix of the scores is singular relative to
# the information matrix; the sandwich then gives standard errors of zero
# for some parameters, and a note says so.
fit_diagnostics <- function(fit, pars, info, se_vec, pi_hat, class_n,
                            labels = names(pars), vc = NULL, hessian = TRUE) {
  at_bound <- at_lower_bound(pars, OpenMx::omxGetParameters(fit, fetch = "lbound"))

  grad <- vc$gradient
  gradient_max <- NA_real_
  if (length(grad) && !anyNA(grad)) {
    g <- grad[!at_bound]
    if (length(g)) gradient_max <- max(abs(g))
  }
  ll_gain <- newton_gain(vc, at_bound)
  hessian_pd <- vc$hessian_pd %||% NA
  scores_pd <- vc$scores_pd %||% NA
  condition_number <- vc$condition_number %||% NA_real_
  empty <- length(class_n) > 1L & class_n == 0L

  notes <- character(0)
  for (i in which(at_bound)) {
    where <- paste(stats::na.omit(c(
      info$indicator[i],
      if (!is.na(info$class_reported[i])) paste("class", info$class_reported[i]))),
      collapse = ", ")
    what <- switch(info$matrix[i], theta = "residual variance",
                   psi = "factor variance", "parameter")
    notes <- c(notes, sprintf("%s at its lower bound%s", what,
                              if (nzchar(where)) paste0(" (", where, ")") else ""))
  }
  if (any(empty)) {
    notes <- c(notes, paste0("no observation assigned to class ",
                             paste(which(empty), collapse = ", ")))
  }
  if (isFALSE(hessian_pd)) {
    notes <- c(notes, "information matrix not positive definite")
  } else if (is.na(hessian_pd) && hessian) {
    notes <- c(notes, "information matrix unavailable")
  } else if (isTRUE(condition_number > 1e6)) {
    notes <- c(notes, sprintf(paste(
      "information matrix ill-conditioned (condition number %s):",
      "some parameters are barely identified"),
      formatC(condition_number, format = "e", digits = 1)))
  }
  if (isFALSE(scores_pd)) {
    notes <- c(notes, paste(
      "outer-product matrix of the scores singular: the robust standard",
      "errors of some parameters are unavailable or not trustworthy (a",
      "class with very few members?)"))
  }

  list(
    admissible = !any(at_bound) && !any(empty) &&
      (isTRUE(hessian_pd) || (!hessian && is.na(hessian_pd))),
    at_bound = labels[at_bound],
    gradient_max = gradient_max,
    ll_gain = ll_gain,
    hessian_pd = hessian_pd,
    scores_pd = scores_pd,
    condition_number = condition_number,
    se_missing = sum(is.na(se_vec)),
    notes = notes
  )
}
