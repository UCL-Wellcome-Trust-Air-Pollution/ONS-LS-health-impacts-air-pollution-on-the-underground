# Top-level user-facing entry point -- Section 5/Step 5 of the plan
# (quality_reports/plans/2026-08-14_sparse-wave-lmtp-estimator-implementation.md).

#' @param trim numeric in (0,1], upper quantile at which the raw (per-period) density ratios are
#'   trimmed before use, matching lmtp_control()'s `.trim` (default 0.999; 1 = no trimming).
#' @param bound numeric, probability bound applied to outcome-regression predictions before the
#'   logistic fluctuation step (matches lmtp's literal 1e-05 used throughout tmle.R).
wlt_control <- function(trim = 0.999, bound = 1e-05, learners_trt_folds = 10,
                         learners_outcome_folds = 10, return_full_fits = FALSE) {
  list(trim = trim, bound = bound, learners_trt_folds = learners_trt_folds,
       learners_outcome_folds = learners_outcome_folds, return_full_fits = return_full_fits)
}

#' Sparse-wave / fine-grid LMTP TMLE
#'
#' TMLE for a sustained modified-treatment-policy shift applied at K exposure/covariate waves,
#' with the outcome (event/censoring) process observed on a T-period fine grid. See
#' papers/ons_ls/notes/sparse_wave_lmtp_estimator.md for the full derivation.
#'
#' @param data wide-format data.frame.
#' @param wave_times integer vector of the K real measurement occasions, e.g. c(1, 11, 21).
#' @param time_horizon T, length of the fine outcome grid.
#' @param A character vector, length K: exposure column at each wave.
#' @param outcome single column name, or (survival) length-`time_horizon` vector of intermediate
#'   + terminal outcome columns -- same convention as lmtp's `outcome` argument.
#' @param shift a two-argument function(data, trt_col) -> shifted values, applied only at the K
#'   wave columns (same signature as lmtp's `shift` argument, e.g. `function(data, trt) data[[trt]] - 10`).
#' @param W,L,C,D,outcome_type,id,bounds,folds,weights see WltTask$initialize().
#' @param learners_trt,learners_outcome character vectors of SuperLearner library names.
#' @param control output of wlt_control().
#'
#' @return list of class "wlt_tmle": estimate, std.error, conf.low/high, eif, outcome_reg,
#'   density_ratios, fits_outcome, fits_trt.
wave_lmtp_tmle <- function(data, wave_times, time_horizon, A, outcome, shift,
                            W = NULL, L = NULL, C = NULL, D = NULL,
                            outcome_type = c("survival", "binomial", "continuous"),
                            id = NULL, bounds = NULL, folds = 10, weights = NULL,
                            learners_trt = "SL.glm", learners_outcome = "SL.glm",
                            control = wlt_control()) {
  outcome_type <- match.arg(outcome_type)

  task <- WltTask$new(
    data = data, wave_times = wave_times, time_horizon = time_horizon,
    A = A, outcome = outcome, W = W, L = L, C = C, D = D,
    outcome_type = outcome_type, id = id, bounds = bounds,
    folds = folds, weights = weights
  )
  task$attach_shifted(shift)

  dr <- wlt_cf_density_ratios(task, learners_trt, control)
  seq_reg <- wlt_cf_tmle(task, dr$density_ratios, learners_outcome, control)

  phi <- wlt_eif(dr$density_ratios, seq_reg$shifted, seq_reg$natural)
  theta <- weighted.mean(seq_reg$shifted[, 1], task$weights)

  phi <- task$rescale(phi)
  theta <- task$rescale(theta)
  se <- wlt_influence_se(phi, theta, task$weights, task$id)

  out <- list(
    estimator = "TMLE",
    estimate = theta,
    std.error = se,
    conf.low = theta - qnorm(0.975) * se,
    conf.high = theta + qnorm(0.975) * se,
    eif = phi,
    outcome_reg = task$rescale(seq_reg$shifted),
    density_ratios = dr$density_ratios,
    fits_outcome = seq_reg$fits,
    fits_trt = dr$fits,
    outcome_type = outcome_type,
    wave_times = wave_times,
    time_horizon = time_horizon,
    task = task
  )
  class(out) <- "wlt_tmle"
  out
}

# Cluster-aware nonparametric efficient-influence-function variance -- notes doc Section 7.
# Reduces to Var(psi_hat) = (1/n^2) sum_i (phi_i - psi_hat)^2 when `id` has no repeated values.
wlt_influence_se <- function(phi, theta, weights, id) {
  dev <- weights * (phi - theta)
  cluster_sum <- tapply(dev, id, sum)
  n_clusters <- length(cluster_sum)
  sqrt(sum(cluster_sum^2)) / n_clusters
}

#' @export
print.wlt_tmle <- function(x, ...) {
  cat(sprintf(
    "Sparse-wave LMTP TMLE\n  Estimate: %.4f\n  SE:       %.4f\n  95%% CI:   (%.4f, %.4f)\n  Waves:    %s\n  Horizon:  %d\n",
    x$estimate, x$std.error, x$conf.low, x$conf.high,
    paste(x$wave_times, collapse = ", "), x$time_horizon
  ))
  invisible(x)
}
