# Construction of OpenMx models from a preset plan.
#
# Each latent class is an MxModel ("class1", "class2", ...) holding its own
# parameter matrices. Equality of a parameter across classes (invariance) is
# imposed by giving the corresponding cells the same label in every class.
# For k >= 2 the class models are combined with mxExpectationMixture; for
# k == 1 the single class model carries the data and an ordinary ML fit
# function.

# Labels for one class under a plan. NULL class index -> shared (invariant).
fmm_labels <- function(indicators, class_idx, plan) {
  list(
    lambda = lab_vec("lambda", indicators,
                     if (plan$lambda_varying) class_idx else NULL),
    nu = lab_vec("nu", indicators, if (plan$nu_varying) class_idx else NULL),
    theta = lab_vec("theta", indicators,
                    if (plan$theta_varying) class_idx else NULL),
    psi = lab_scalar("psi", if (plan$psi_varying) class_idx else NULL),
    alpha = lab_scalar("alpha", if (plan$alpha_varying) class_idx else NULL)
  )
}

build_class_model <- function(class_idx, indicators, plan, values,
                              vector_ll = TRUE) {
  J <- length(indicators)
  lab <- fmm_labels(indicators, class_idx, plan)
  name <- paste0("class", class_idx)

  common <- list(
    OpenMx::mxMatrix("Full", nrow = 1, ncol = J, free = TRUE,
                     values = values$nu, labels = lab$nu, name = "Nu"),
    OpenMx::mxMatrix("Diag", nrow = J, ncol = J, free = TRUE,
                     values = values$theta, labels = lab$theta,
                     lbound = theta_lbound, name = "Theta")
  )

  if (plan$factor) {
    alpha_free <- plan$alpha_varying && class_idx > 1L
    psi_free <- plan$psi_varying && class_idx > 1L
    parts <- c(common, list(
      OpenMx::mxMatrix("Full", nrow = J, ncol = 1, free = TRUE,
                       values = values$lambda, labels = lab$lambda,
                       name = "Lambda"),
      OpenMx::mxMatrix("Symm", nrow = 1, ncol = 1, free = psi_free,
                       values = if (psi_free) values$psi else 1,
                       labels = lab$psi, lbound = psi_lbound, name = "Psi"),
      OpenMx::mxMatrix("Full", nrow = 1, ncol = 1, free = alpha_free,
                       values = if (alpha_free) values$alpha else 0,
                       labels = lab$alpha, name = "Alpha"),
      # base-R operators only: OpenMx resolves algebra symbols through the
      # global search path, so OpenMx-specific operators like %&% break when
      # the package is used without library(OpenMx)
      OpenMx::mxAlgebra(Lambda %*% Psi %*% t(Lambda) + Theta,
                        name = "expCov"),
      OpenMx::mxAlgebra(Nu + t(Lambda %*% Alpha), name = "expMean")
    ))
  } else {
    parts <- c(common, list(
      OpenMx::mxAlgebra(Theta, name = "expCov"),
      OpenMx::mxAlgebra(Nu, name = "expMean")
    ))
  }

  args <- c(list(name), parts, list(
    OpenMx::mxExpectationNormal(covariance = "expCov", means = "expMean",
                                dimnames = indicators),
    OpenMx::mxFitFunctionML(vector = vector_ll)
  ))
  do.call(OpenMx::mxModel, args)
}

build_mixture_model <- function(data, indicators, k, plan, values_list,
                                name = NULL) {
  name <- name %||% paste0(plan$model, "_k", k)
  dat <- OpenMx::mxData(observed = data[indicators], type = "raw")

  if (k == 1L) {
    cls <- build_class_model(1L, indicators, plan, values_list[[1L]],
                             vector_ll = FALSE)
    return(OpenMx::mxModel(cls, dat, name = name))
  }

  cls <- lapply(seq_len(k), function(ci) {
    build_class_model(ci, indicators, plan, values_list[[ci]], vector_ll = TRUE)
  })
  args <- c(list(name, dat), cls, list(
    OpenMx::mxMatrix("Full", nrow = 1, ncol = k,
                     free = c(rep(TRUE, k - 1L), FALSE), values = 0,
                     labels = paste0("logitpi_c", seq_len(k)), name = "weights"),
    OpenMx::mxExpectationMixture(components = paste0("class", seq_len(k)),
                                 weights = "weights", scale = "softmax"),
    OpenMx::mxFitFunctionML()
  ))
  do.call(OpenMx::mxModel, args)
}

# Orientation of the factor. Fixing the factor variance sets the scale of the
# factor but not its sign: multiplying the loadings (and the factor means,
# where they are free) by -1 gives the same likelihood. The reported
# orientation is the one in which the loadings sum to a positive number;
# with class-specific loadings (fmm4) the rule is applied class by class,
# because each class then has its own reflection. `pars` is a named vector
# of free parameters; the reflected vector is returned.
orient_factor <- function(pars, plan, indicators) {
  if (!plan$factor) return(pars)
  info <- parse_labels(names(pars), indicators)
  is_lambda <- info$matrix %in% "lambda"
  is_alpha <- info$matrix %in% "alpha"
  if (plan$lambda_varying) {
    for (ci in unique(stats::na.omit(info$class[is_lambda]))) {
      sel <- is_lambda & info$class %in% ci
      if (sum(pars[sel]) < 0) {
        pars[sel] <- -pars[sel]
        flip <- is_alpha & info$class %in% ci
        pars[flip] <- -pars[flip]
      }
    }
  } else if (sum(pars[is_lambda]) < 0) {
    pars[is_lambda] <- -pars[is_lambda]
    pars[is_alpha] <- -pars[is_alpha]
  }
  pars
}

# Per-run optimizer options. Stage 1 is an exploratory pass (no standard
# errors, loose tolerance, generous iteration ceiling); stage 2 runs to full
# convergence without SEs; stage 3 is the single final pass that computes the
# Hessian. Stage 1 must be allowed to descend far enough that slow-converging
# basins (e.g. wide-variance classes) are ranked fairly for stage 2 --
# a tight iteration cap here systematically filters out such solutions.
apply_stage_options <- function(model, stage, iter_initial = 500L) {
  model <- OpenMx::mxOption(model, "Standard Errors",
                            if (stage == 3L) "Yes" else "No")
  model <- OpenMx::mxOption(model, "Calculate Hessian",
                            if (stage == 3L) "Yes" else "No")
  if (stage == 1L) {
    model <- OpenMx::mxOption(model, "Major iterations", max(iter_initial, 500L))
    # Deliberately NO loosened optimality tolerance here: near wide-variance
    # basins the surface is flat, so early stopping ranks those starts badly
    # and they never reach stage 2. Full-precision stage-1 runs are what make
    # the global optimum reachable; stage 2 then merely polishes the best.
  }
  model
}
