# ggplot2 visualizations. All functions return ggplot objects.

#' Information-criterion elbow plot
#'
#' @param run A `fmmflow_run` from [fit_fmm()].
#' @param criteria Which criteria to draw.
#' @return A ggplot object.
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:3, model = "lpa",
#'                starts = fmm_starts(4, 2, seed = 1), verbose = FALSE)
#' plot_ic(run)
#' }
#' @export
plot_ic <- function(run, criteria = c("AIC", "BIC", "aBIC")) {
  stopifnot(inherits(run, "fmmflow_run"))
  criteria <- match.arg(criteria, c("AIC", "BIC", "aBIC", "CAIC", "AWE"),
                        several.ok = TRUE)
  tab <- run$table
  df <- do.call(rbind, lapply(criteria, function(cr) {
    data.frame(k = tab$k, criterion = cr, value = tab[[cr]])
  }))
  ggplot(df, aes(x = k, y = value, colour = criterion, group = criterion)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    scale_x_continuous(breaks = sort(unique(df$k))) +
    labs(x = "Number of classes (k)", y = "Information criterion",
         colour = NULL,
         title = paste0("Class enumeration: ", run$model)) +
    theme_minimal()
}

#' Class profile plot
#'
#' Plots the model-implied indicator means of each latent class (for the
#' `fma`/`fmm3`/`fmm4`/`lpa` presets these equal the class-specific
#' intercepts/means; for `fmm1`/`fmm2` they combine invariant intercepts
#' with the class factor means).
#'
#' @param fit A `fmmflow_fit`.
#' @param standardized If `TRUE`, profiles are shown in sample z-score units
#'   of each indicator.
#' @return A ggplot object.
#' @examples
#' \donttest{
#' fit <- fit_fmm_single(fmm_sim, paste0("y", 1:6), k = 3, model = "fma",
#'                       starts = fmm_starts(6, 2, seed = 1))
#' plot_profiles(fit)
#' }
#' @export
plot_profiles <- function(fit, standardized = FALSE) {
  stopifnot(inherits(fit, "fmmflow_fit"))
  ind <- fit$indicators
  m <- colMeans(fit$data, na.rm = TRUE)
  s <- vapply(fit$data, function(col) stats::sd(col, na.rm = TRUE), numeric(1))
  df <- do.call(rbind, lapply(seq_len(fit$k), function(kk) {
    val <- fit$mu[[kk]]
    if (standardized) val <- (val - m) / s
    data.frame(
      class_label = sprintf("Class %d (%.1f%%)", kk, 100 * fit$weights[kk]),
      indicator = factor(ind, levels = ind),
      value = val
    )
  }))
  ggplot(df, aes(x = indicator, y = value, colour = class_label,
                 group = class_label)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    labs(x = NULL,
         y = if (standardized) "Model-implied mean (z units)"
             else "Model-implied mean",
         colour = NULL,
         title = sprintf("%s, k = %d", fit$model, fit$k)) +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
}

#' Entropy across class counts
#'
#' @param run A `fmmflow_run`.
#' @return A ggplot object (k = 1 is omitted; entropy is undefined there).
#' @examples
#' \donttest{
#' run <- fit_fmm(fmm_sim, paste0("y", 1:6), classes = 1:3, model = "lpa",
#'                starts = fmm_starts(4, 2, seed = 1), verbose = FALSE)
#' plot_entropy(run)
#' }
#' @export
plot_entropy <- function(run) {
  stopifnot(inherits(run, "fmmflow_run"))
  tab <- run$table
  df <- tab[!is.na(tab$entropy), c("k", "entropy")]
  if (!nrow(df)) stop("No models with k >= 2 in this run.", call. = FALSE)
  ggplot(df, aes(x = k, y = entropy)) +
    geom_line(linewidth = 0.7) +
    geom_point(size = 2) +
    scale_x_continuous(breaks = df$k) +
    labs(x = "Number of classes (k)", y = "Relative entropy",
         title = paste0("Classification precision: ", run$model)) +
    theme_minimal()
}
