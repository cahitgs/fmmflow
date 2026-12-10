# Running Mplus from R and reading the pieces of its output the benchmark uses.
# No third-party parser is involved: every value compared with fmmflow is
# read from a labelled line of the .out file by the patterns below.

mplus_exe <- function() {
  exe <- Sys.getenv("MPLUS_EXE", unset = "C:/Program Files/Mplus/Mplus.exe")
  if (!file.exists(exe)) {
    stop("Mplus executable not found at ", exe,
         "; set the MPLUS_EXE environment variable.", call. = FALSE)
  }
  exe
}

# Write `lines` to <dir>/<name>.inp, run Mplus there, return the .out path.
# Names are lower case because Mplus lower-cases the output file name.
run_mplus <- function(lines, dir, name) {
  stopifnot(identical(name, tolower(name)), all(nchar(lines) <= 90L))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  writeLines(lines, file.path(dir, paste0(name, ".inp")))
  old <- setwd(dir)
  on.exit(setwd(old), add = TRUE)
  out <- paste0(name, ".out")
  unlink(out)
  system2(mplus_exe(), args = paste0(name, ".inp"), stdout = FALSE, stderr = FALSE)
  if (!file.exists(out)) stop("Mplus produced no output for ", name, call. = FALSE)
  file.path(dir, out)
}

num_after <- function(lines, pattern) {
  hit <- grep(pattern, lines, value = TRUE)
  if (!length(hit)) return(NA_real_)
  as.numeric(sub(paste0(".*", pattern, "\\s+(-?[0-9.]+).*"), "\\1", hit[1]))
}

parse_mplus_out <- function(path) {
  x <- readLines(path, warn = FALSE)
  # Mplus wraps its warnings, so a phrase can be split over two lines; the
  # warnings are searched in the text with all white space collapsed.
  flat <- gsub("[[:space:]]+", " ", paste(x, collapse = " "))
  flag <- function(p) grepl(p, flat, fixed = TRUE)

  # final-stage loglikelihoods of the random starts, best first; the table
  # sits between its own heading and the MODEL FIT INFORMATION section
  final_ll <- numeric(0)
  from <- grep("Final stage loglikelihood values at local maxima", x, fixed = TRUE)
  to <- grep("^MODEL FIT INFORMATION", x)
  if (length(from) && length(to) && to[1] > from[1]) {
    seg <- x[from[1]:to[1]]
    ll_lines <- regmatches(seg, regexec(
      "^\\s+(-?[0-9]+\\.[0-9]{3})\\s+(unperturbed|[0-9]+)\\s+[0-9]+\\s*$", seg))
    final_ll <- as.numeric(vapply(ll_lines[lengths(ll_lines) > 0], `[`, "", 2L))
  }

  # class proportions based on the estimated model
  props <- numeric(0)
  at <- grep("BASED ON THE ESTIMATED MODEL", x, fixed = TRUE)
  if (length(at)) {
    end <- grep("BASED ON ESTIMATED POSTERIOR PROBABILITIES", x, fixed = TRUE)
    end <- if (length(end)) end[1] else min(length(x), at[1] + 40L)
    seg <- x[at[1]:end]
    m <- regmatches(seg, regexec("^\\s+([0-9]+)\\s+([0-9.]+)\\s+([0-9.]+)\\s*$", seg))
    props <- as.numeric(vapply(m[lengths(m) > 0], `[`, "", 4L))
  }

  ll <- num_after(x, "H0 Value")
  list(
    version = sub("^Mplus VERSION\\s+", "", x[1]),
    ll = ll,
    npar = num_after(x, "Number of Free Parameters"),
    scaling = num_after(x, "H0 Scaling Correction Factor"),
    aic = num_after(x, "Akaike \\(AIC\\)"),
    bic = num_after(x, "Bayesian \\(BIC\\)"),
    abic = num_after(x, "Sample-Size Adjusted BIC"),
    entropy = num_after(x, "^\\s+Entropy"),
    props = props,
    final_ll = final_ll,
    n_best = if (length(final_ll)) sum(abs(final_ll - max(final_ll)) < 5e-4) else NA_integer_,
    replicated = if (flag("THE BEST LOGLIKELIHOOD VALUE HAS BEEN REPLICATED")) TRUE
                 else if (flag("WAS NOT REPLICATED")) FALSE else NA,
    not_terminated = flag("DID NOT TERMINATE NORMALLY"),
    npd = flag("NOT POSITIVE DEFINITE"),
    negative_variance = {
      # Mplus does not bound variances; a negative estimate is an improper
      # solution whether or not a warning accompanies it
      r <- parse_mplus_results(path)
      !is.null(r) && any(r$est[r$section %in% c("Variances", "Residual Variances")] < 0)
    },
    # the warning about the standard errors, not the one about an
    # unreplicated loglikelihood ("THE SOLUTION MAY NOT BE TRUSTWORTHY")
    se_warning = flag("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES MAY NOT BE TRUSTWORTHY") ||
      flag("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES COULD NOT BE COMPUTED"),
    n_obs = num_after(x, "Number of observations"),
    fixed_to_avoid_singularity = flag("FIXED TO AVOID SINGULARITY"),
    input_error = flag("*** ERROR")
  )
}

# The MODEL RESULTS table as a data frame: one row per printed parameter,
# with the latent class (0 for the class-weight logits), the section
# heading ("BY", "Means", "Intercepts", "Variances", "Residual Variances"),
# the parameter name, the estimate, its standard error, and Est./S.E.
parse_mplus_results <- function(path) {
  x <- readLines(path, warn = FALSE)
  from <- grep("^MODEL RESULTS", x)[1L]
  to <- grep("^QUALITY OF NUMERICAL RESULTS", x)
  to <- to[to > from][1L]
  if (is.na(from) || is.na(to)) return(NULL)
  cls <- NA_integer_
  section <- NA_character_
  rows <- list()
  for (ln in x[(from + 1L):(to - 1L)]) {
    if (grepl("^Latent Class [0-9]+", ln)) {
      cls <- as.integer(sub("^Latent Class ([0-9]+).*", "\\1", ln))
    } else if (grepl("^Categorical Latent Variables", ln)) {
      cls <- 0L
    } else if (grepl("^ [A-Za-z]", ln)) {
      section <- trimws(ln)
      if (grepl(" BY$", section)) section <- "BY"
    } else {
      m <- regmatches(ln, regexec(
        "^\\s+(\\S+)\\s+(-?[0-9.]+)\\s+(-?[0-9.]+)\\s+(-?[0-9.]+)\\s+(-?[0-9.]+)\\s*$", ln))[[1L]]
      if (length(m)) {
        rows[[length(rows) + 1L]] <- data.frame(
          class = cls, section = section, param = m[2L], est = as.numeric(m[3L]),
          se = as.numeric(m[4L]), z = as.numeric(m[5L]), stringsAsFactors = FALSE)
      }
    }
  }
  do.call(rbind, rows)
}

# Class-specific means and covariance matrices implied by the printed Mplus
# estimates, and the class proportions. Comparing implied moments rather
# than raw parameters removes the choice of reference class.
mplus_moments <- function(res, props, y = paste0("Y", 1:6)) {
  K <- length(props)
  lapply(seq_len(K), function(k) {
    r <- res[res$class == k, ]
    pick <- function(section, names) {
      v <- r$est[r$section == section][match(names, r$param[r$section == section])]
      v
    }
    has_factor <- any(r$section == "BY")
    if (has_factor) {
      lam <- pick("BY", y)
      nu <- pick("Intercepts", y)
      theta <- pick("Residual Variances", y)
      alpha <- pick("Means", "G")
      psi <- pick("Variances", "G")
      list(mu = nu + lam * alpha, sigma = psi * tcrossprod(lam) + diag(theta),
           lambda = lam, nu = nu, theta = theta, alpha = alpha, psi = psi,
           prop = props[k])
    } else {
      mu <- pick("Means", y)
      theta <- pick("Variances", y)
      list(mu = mu, sigma = diag(theta), lambda = NULL, nu = mu, theta = theta,
           alpha = NA_real_, psi = NA_real_, prop = props[k])
    }
  })
}

# Which fmmflow class corresponds to each Mplus class: the assignment that
# minimizes the summed distance between class mean vectors (all
# permutations are tried; K is small).
match_classes <- function(mu_mplus, mu_fmmflow) {
  K <- length(mu_mplus)
  if (K == 1L) return(1L)
  perms <- function(v) {
    if (length(v) == 1L) return(list(v))
    do.call(c, lapply(seq_along(v), function(i) lapply(perms(v[-i]), function(p) c(v[i], p))))
  }
  cost <- function(p) sum(vapply(seq_len(K), function(k) {
    sum((mu_mplus[[k]] - mu_fmmflow[[p[k]]])^2)
  }, numeric(1)))
  all_p <- perms(seq_len(K))
  all_p[[which.min(vapply(all_p, cost, numeric(1)))]]
}
