# Vendored from lmtp (Williams & Diaz), R/eif.R, commit f04a2b47f46debc515ce4ae778e05ebfde922c44.
# Verbatim logic (renamed wlt_ prefix). Used only for the TMLE variance (Section 7 of
# notes/sparse_wave_lmtp_estimator.md) -- not for the point estimate, which comes from the
# targeted prediction matrix directly (see R/outcome_regression.R, R/estimator.R).

wlt_eif <- function(density_ratios, shifted, natural, time, time_horizon) {
  if (missing(time_horizon)) time_horizon <- ncol(density_ratios)
  if (missing(time)) time <- 1
  residuals <- shifted[, (time + 1):(time_horizon + 1), drop = FALSE] - natural[, time:time_horizon, drop = FALSE]
  rowSums(wlt_compute_weights(density_ratios, time, time_horizon) * residuals, na.rm = TRUE) + shifted[, time]
}

wlt_compute_weights <- function(density_ratios, time, time_horizon) {
  out <- t(apply(density_ratios[, time:time_horizon, drop = FALSE], 1, cumprod))
  if (ncol(out) > ncol(density_ratios)) return(t(out))
  out
}
