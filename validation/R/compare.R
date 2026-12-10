# Parameter-level comparison of one fmmflow solution with one Mplus output.
#
# `fm` is the light list returned by the grid workers (see 20_grid.R): the
# class proportions, implied moments, tidy estimates with both sets of
# standard errors, posterior probabilities, and the reported class that is
# the model's reference class. Everything is compared after the classes of
# the two programs have been matched on their implied mean vectors.
#
# Mplus prints three decimals, so a difference of up to 0.0005 can be pure
# rounding; implied moments are products of rounded numbers and can differ
# by a little more. For standard errors the printed Est./S.E. ratio is used
# to recover more digits than the printed standard error has (see
# mplus_se()).

# The Mplus standard error of a parameter, as precisely as the output
# allows, and how precisely that is. Two readings are available: the
# printed standard error (known to +-0.0005) and estimate / (Est./S.E.)
# (both known to +-0.0005). The one with the smaller relative uncertainty
# is returned, with that uncertainty.
mplus_se <- function(est, se, z) {
  bound_printed <- 0.0005 / abs(se)
  usable <- is.finite(z) & abs(z) < 900 & abs(z) > 0 & abs(est) > 0
  bound_ratio <- ifelse(usable, 0.0005 / abs(est) + 0.0005 / abs(z), Inf)
  from_ratio <- ifelse(usable, abs(est / z), NA_real_)
  better <- bound_ratio < bound_printed
  data.frame(se = ifelse(better, from_ratio, se),
             bound = ifelse(better, bound_ratio, bound_printed))
}

compare_pair <- function(fm, mplus_out, cprob_file = NULL, y = paste0("y", 1:6),
                         id = NULL, estimator = c("MLR", "ML")) {
  estimator <- match.arg(estimator)
  K <- fm$k
  J <- length(y)
  Y <- toupper(y)
  res <- parse_mplus_results(mplus_out)
  mp <- parse_mplus_out(mplus_out)
  out <- list(max_d_prop = NA_real_, max_d_mean = NA_real_, max_d_cov = NA_real_,
              d_entropy = NA_real_, same_reference = NA, n_par_compared = NA_integer_,
              max_d_est = NA_real_, max_d_se = NA_real_, n_se_precise = NA_integer_,
              max_rel_d_se = NA_real_, max_d_posterior = NA_real_,
              modal_agreement = NA_real_)
  if (is.null(res) || length(mp$props) != K) return(as.data.frame(out))
  mom <- mplus_moments(res, mp$props, Y)
  p <- match_classes(lapply(mom, `[[`, "mu"), fm$mu)   # Mplus class k <-> fmmflow p[k]

  out$max_d_prop <- max(abs(mp$props - fm$weights[p]))
  out$max_d_mean <- max(vapply(seq_len(K), function(k) {
    max(abs(mom[[k]]$mu - fm$mu[[p[k]]]))
  }, numeric(1)))
  out$max_d_cov <- max(vapply(seq_len(K), function(k) {
    max(abs(mom[[k]]$sigma - unname(fm$sigma[[p[k]]])))
  }, numeric(1)))
  if (K > 1L) out$d_entropy <- abs(mp$entropy - fm$entropy)

  # --- parameters and standard errors ---------------------------------------
  # Every free parameter that Mplus prints is compared with the same
  # quantity computed from the fmmflow solution.
  #
  # The two programs need not use the same parameterization. Where the
  # factor mean and variance are free (fmm1, fmm2) each program fixes them
  # in one class, and the class-weight logits have one reference class; the
  # programs choose these classes by their own class order. The fmmflow
  # solution is therefore expressed in the parameterization of the Mplus
  # output. With b the fmmflow class matched to the Mplus reference class of
  # the factor (Mplus class 1), moving the origin of the factor to the mean
  # of class b and its unit to the standard deviation of class b gives
  #   lambda' = lambda sqrt(psi_b),         nu' = nu + lambda alpha_b,
  #   alpha_c' = (alpha_c - alpha_b) / sqrt(psi_b),   psi_c' = psi_c / psi_b,
  # and residual variances do not change; a logit becomes its difference
  # from the logit of the class matched to the last Mplus class. When the
  # reference classes coincide all of this is the identity. Standard errors
  # follow by the delta method from fmmflow's covariance matrix of the
  # estimates, with the Jacobian obtained by central differences.
  est <- fm$estimates
  has_ref <- any(est$matrix %in% c("alpha", "psi"))
  out$same_reference <- !has_ref || p[1L] == fm$reference_class
  V <- if (!is.null(fm$vcov)) fm$vcov[[if (estimator == "ML") "ml" else "robust"]] else NULL
  have_V <- !is.null(V) && identical(rownames(V), est$label) && !anyNA(V)
  factor_model <- any(res$section == "BY")
  value <- function(b, matrix, indicator, class, default) {
    hit <- est$matrix == matrix &
      (if (is.na(indicator)) is.na(est$indicator) else est$indicator %in% indicator) &
      (is.na(est$class) | est$class %in% class)
    if (sum(hit) == 1L) b[hit] else default
  }
  # the list of Mplus parameters, each with the fmmflow quantity it equals
  target <- list()
  add <- function(section, param, mplus_class, matrix, indicator, fm_class) {
    r <- res[res$class == mplus_class & res$section == section & res$param == param, ]
    if (nrow(r) != 1L) return(invisible())
    # The factor mean and variance are free only in the presets that have
    # them as parameters, and there only outside the Mplus reference class
    # (class 1; see mplus_syntax.R). Fixed values are not compared.
    if (matrix %in% c("alpha", "psi") &&
        (mplus_class == 1L || !any(est$matrix == matrix))) return(invisible())
    target[[length(target) + 1L]] <<- data.frame(
      matrix = matrix, indicator = indicator, mplus_class = mplus_class,
      fm_class = fm_class, est_mplus = r$est, se_mplus = r$se, z_mplus = r$z,
      stringsAsFactors = FALSE)
  }
  for (k in seq_len(K)) {
    for (j in seq_len(J)) {
      if (factor_model) add("BY", Y[j], k, "lambda", y[j], p[k])
      add(if (factor_model) "Intercepts" else "Means", Y[j], k, "nu", y[j], p[k])
      add(if (factor_model) "Residual Variances" else "Variances", Y[j], k,
          "theta", y[j], p[k])
    }
    if (factor_model) {
      add("Means", "G", k, "alpha", NA, p[k])
      add("Variances", "G", k, "psi", NA, p[k])
    }
  }
  if (K > 1L) for (k in seq_len(K - 1L)) {
    r <- res[res$class == 0L & res$param == paste0("C#", k), ]
    if (nrow(r) == 1L) {
      target[[length(target) + 1L]] <- data.frame(
        matrix = "logitpi", indicator = NA_character_, mplus_class = k, fm_class = p[k],
        est_mplus = r$est, se_mplus = r$se, z_mplus = r$z, stringsAsFactors = FALSE)
    }
  }
  if (length(target)) {
    pr <- do.call(rbind, target)
    b_ref <- p[1L]                         # fmmflow class of the Mplus factor reference
    g <- function(b) {
      alpha_b <- value(b, "alpha", NA, b_ref, 0)
      psi_b <- value(b, "psi", NA, b_ref, 1)
      vapply(seq_len(nrow(pr)), function(i) {
        cl <- pr$fm_class[i]
        ind <- pr$indicator[i]
        switch(pr$matrix[i],
          lambda = value(b, "lambda", ind, cl, 0) * sqrt(psi_b),
          nu = value(b, "nu", ind, cl, 0) + value(b, "lambda", ind, cl, 0) * alpha_b,
          theta = value(b, "theta", ind, cl, NA_real_),
          alpha = (value(b, "alpha", NA, cl, 0) - alpha_b) / sqrt(psi_b),
          psi = value(b, "psi", NA, cl, 1) / psi_b,
          logitpi = value(b, "logitpi", NA, cl, 0) - value(b, "logitpi", NA, p[K], 0))
      }, numeric(1))
    }
    b0 <- est$estimate
    pr$est_fm <- g(b0)
    pr$se_fm <- NA_real_
    if (have_V) {
      h <- 1e-6 * pmax(1, abs(b0))
      Jac <- vapply(seq_along(b0), function(i) {
        up <- b0; up[i] <- up[i] + h[i]
        dn <- b0; dn[i] <- dn[i] - h[i]
        (g(up) - g(dn)) / (2 * h[i])
      }, numeric(nrow(pr)))
      Jac <- matrix(Jac, nrow = nrow(pr))
      pr$se_fm <- sqrt(pmax(rowSums((Jac %*% V) * Jac), 0))
    } else if (isTRUE(out$same_reference)) {
      # without the covariance matrix only the parameters that are the same
      # in both parameterizations have a standard error to compare
      se <- if (estimator == "ML") est$se else est$se_robust
      for (i in seq_len(nrow(pr))) {
        s <- value(se, pr$matrix[i], pr$indicator[i], pr$fm_class[i], NA_real_)
        if (pr$matrix[i] != "logitpi" || p[K] == fm$logit_reference %||% -1L) pr$se_fm[i] <- s
      }
    }
    # The two programs may report a factor in opposite orientations: one
    # reflection for all classes when the loadings are invariant, one per
    # class when they are class-specific.
    lam <- pr$matrix == "lambda"
    per_class <- any(!is.na(est$class[est$matrix == "lambda"]))
    groups <- if (per_class) split(seq_len(nrow(pr)), pr$mplus_class) else
      list(seq_len(nrow(pr)))
    for (gr in groups) {
      gl <- gr[lam[gr]]
      if (length(gl) && sum(pr$est_mplus[gl] * pr$est_fm[gl]) < 0) {
        flip <- gr[pr$matrix[gr] %in% c("lambda", "alpha")]
        pr$est_mplus[flip] <- -pr$est_mplus[flip]
      }
    }
    # an invariant parameter is printed once per class by Mplus
    key <- paste(pr$matrix, pr$indicator,
                 ifelse(vapply(seq_len(nrow(pr)), function(i) {
                   hit <- est$matrix == pr$matrix[i] &
                     (if (is.na(pr$indicator[i])) is.na(est$indicator)
                      else est$indicator %in% pr$indicator[i])
                   any(hit) && all(is.na(est$class[hit]))
                 }, logical(1)), "all", pr$fm_class))
    pr <- pr[!duplicated(key), ]
    ref <- mplus_se(pr$est_mplus, pr$se_mplus, pr$z_mplus)
    out$n_par_compared <- nrow(pr)
    out$max_d_est <- max(abs(pr$est_mplus - pr$est_fm))
    with_se <- is.finite(pr$se_fm)
    out$max_d_se <- if (any(with_se)) max(abs(pr$se_mplus - pr$se_fm)[with_se]) else NA_real_
    # relative differences, for the parameters whose Mplus standard error
    # can be read to within 0.2%
    precise <- is.finite(ref$bound) & ref$bound <= 0.002 & with_se
    out$n_se_precise <- sum(precise)
    out$max_rel_d_se <- if (any(precise)) {
      max(abs(pr$se_fm[precise] / ref$se[precise] - 1))
    } else {
      NA_real_
    }
  }

  # --- casewise posterior probabilities -----------------------------------
  if (!is.null(cprob_file) && file.exists(cprob_file) && K > 1L) {
    cp <- utils::read.table(cprob_file, na.strings = "*")
    # saved columns: the J indicators, K posterior probabilities, the modal
    # class, and the identifier last
    post_mp <- as.matrix(cp[, J + seq_len(K)])
    ord <- if (!is.null(id)) match(id, cp[[ncol(cp)]]) else seq_len(nrow(cp))
    post_mp <- post_mp[ord, , drop = FALSE]
    post_fm <- fm$posterior[, p, drop = FALSE]
    if (nrow(post_mp) == nrow(post_fm) && !anyNA(ord)) {
      out$max_d_posterior <- max(abs(post_mp - post_fm))
      out$modal_agreement <- mean(max.col(post_mp, ties.method = "first") ==
                                    max.col(post_fm, ties.method = "first"))
    }
  }
  as.data.frame(out)
}
