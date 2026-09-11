# Per-period survival curve wrapper -- mirrors lmtp's lmtp_survival() (lmtp/R/lmtp_survival.R),
# adapted for the sparse-wave design. wave_lmtp_tmle() itself only targets a single time horizon
# (see estimator.R / notes doc Section 7 for why the per-period columns in $outcome_reg are NOT
# a survival curve -- by the tower property, E[outcome_reg[,t]] is the same quantity for every t).
#
# To get an actual curve, lmtp re-runs the whole estimator once per truncated horizon T' = 1..T,
# then (a) fixes a scale inconsistency at T'=1 specifically, and (b) applies isotonic regression
# so the resulting curve is guaranteed monotone (T independently-fit models won't be on their
# own). We do the same, with one addition lmtp doesn't need: at each truncated horizon T', only
# the waves that have actually occurred by T' are included (wave_times/A/L truncated to
# wave_times <= T'), not just the outcome/censoring columns.
#
# No new package dependency: lmtp's isotonic_projection() uses isotone::gpava(); we vendor a
# plain pool-adjacent-violators implementation (wlt_pava()) instead, since isotone is an
# unweighted-average least-squares isotonic fit with no exotic requirements -- keeping this
# wrapper's dependency footprint identical to the rest of the estimator (R6 + SuperLearner only).

# Pool-adjacent-violators algorithm: closest (weighted least-squares) non-decreasing sequence to
# `y`. Standard stack-based PAVA -- push each value as its own block; while the last two blocks
# violate monotonicity, merge them (weighted average); repeat.
wlt_pava <- function(y, w = rep(1, length(y))) {
  block_val <- numeric(0)
  block_w <- numeric(0)
  block_n <- integer(0)
  for (i in seq_along(y)) {
    block_val <- c(block_val, y[i])
    block_w <- c(block_w, w[i])
    block_n <- c(block_n, 1L)
    while (length(block_val) > 1 && block_val[length(block_val)] < block_val[length(block_val) - 1]) {
      last <- length(block_val)
      new_w <- block_w[last - 1] + block_w[last]
      new_val <- (block_val[last - 1] * block_w[last - 1] + block_val[last] * block_w[last]) / new_w
      block_val <- c(block_val[seq_len(last - 2)], new_val)
      block_w <- c(block_w[seq_len(last - 2)], new_w)
      block_n <- c(block_n[seq_len(last - 2)], block_n[last - 1] + block_n[last])
    }
  }
  rep(block_val, block_n)
}

# Truncated horizon 1 is fit with outcome_type = "binomial" (single terminal column, no
# intermediate N's -- matches lmtp_survival()'s convention), so WltTask never applies the
# event-free flip there (that only happens for outcome_type = "survival"). Every other horizon
# IS fit as "survival" and so IS on the event-free scale. Flip time 1 to match, exactly mirroring
# lmtp's fix_surv_time1() (lmtp/R/utils.R).
wlt_fix_surv_time1 <- function(estimates) {
  e1 <- estimates[[1]]
  estimates[[1]]$estimate <- 1 - e1$estimate
  estimates[[1]]$eif <- 1 - e1$eif
  estimates[[1]]$conf.low <- 1 - e1$conf.high
  estimates[[1]]$conf.high <- 1 - e1$conf.low
  estimates
}

# Enforces the event probability (1 - estimate) is non-decreasing across horizons -- matches
# lmtp's isotonic_projection(): only the point estimate is smoothed, eif/SE are left as-is (the
# reported curve is monotone; the uncertainty bands still reflect each horizon's own fit).
wlt_isotonic_projection <- function(estimates) {
  point <- vapply(estimates, function(e) e$estimate, double(1))
  event_prob <- 1 - point
  iso_event_prob <- wlt_pava(event_prob)
  for (i in seq_along(estimates)) {
    estimates[[i]]$estimate <- 1 - iso_event_prob[i]
  }
  estimates
}

#' Per-period survival curve for a sparse-wave sustained shift
#'
#' Re-runs wave_lmtp_tmle() once per truncated horizon T' = 1..length(outcome), truncating
#' wave_times/A/L to only the waves that have occurred by T' at each step, then stitches the
#' results into a monotone curve. See survival_curve.R header and
#' papers/ons_ls/notes/sparse_wave_lmtp_estimator.md for the full rationale.
#'
#' NOTE on cost: this calls wave_lmtp_tmle() length(outcome) times, and each truncated horizon
#' T' does O(T') work -- total cost is roughly O(T^2) in the number of periods, not O(T). This
#' can be considerably slower than a single wave_lmtp_tmle() call. Each truncated-horizon fit is
#' independent of the others, so if you need this faster, the loop below is a natural candidate
#' for external parallelization (e.g. future_lapply()) -- deliberately left sequential here to
#' avoid re-introducing the nested-parallelism issues from the ranger/future discussion.
#'
#' @inheritParams wave_lmtp_tmle
#' @return list of class "wlt_survival", length(outcome) elements, each a "wlt_tmle" fit object
#'   for that truncated horizon (already scale-corrected and isotonically projected).
wave_lmtp_survival <- function(data, wave_times, A, outcome, shift,
                                W = NULL, L = NULL, C = NULL, D = NULL,
                                id = NULL, bounds = NULL, folds = 10, weights = NULL,
                                learners_trt = "SL.glm", learners_outcome = "SL.glm",
                                control = wlt_control()) {
  Tfull <- length(outcome)
  if (Tfull < 2) stop("wave_lmtp_survival() needs at least 2 periods; use wave_lmtp_tmle() directly for a single horizon.")

  estimates <- vector("list", Tfull)

  for (Tprime in seq_len(Tfull)) {
    active <- wave_times <= Tprime
    wave_times_t <- wave_times[active]
    A_t <- A[active]
    L_t <- if (is.null(L)) NULL else L[active]
    C_t <- if (is.null(C)) NULL else C[seq_len(Tprime)]
    D_t <- if (is.null(D)) NULL else D[seq_len(Tprime)]
    outcome_t <- outcome[seq_len(Tprime)]
    outcome_type_t <- if (Tprime == 1) "binomial" else "survival"

    estimates[[Tprime]] <- wave_lmtp_tmle(
      data = data, wave_times = wave_times_t, time_horizon = Tprime,
      A = A_t, outcome = outcome_t, shift = shift,
      W = W, L = L_t, C = C_t, D = D_t,
      outcome_type = outcome_type_t,
      id = id, bounds = bounds, folds = folds, weights = weights,
      learners_trt = learners_trt, learners_outcome = learners_outcome,
      control = control
    )
  }

  estimates <- wlt_fix_surv_time1(estimates)
  estimates <- wlt_isotonic_projection(estimates)

  class(estimates) <- "wlt_survival"
  estimates
}

# Plain function, not an S3 method on an external `tidy` generic -- keeps this dependency-free
# (broom/generics aren't part of this project's dependency footprint; see README.md).
wlt_tidy_survival <- function(x) {
  data.frame(
    time = seq_along(x),
    survival = vapply(x, function(e) e$estimate, double(1)),
    event_prob = 1 - vapply(x, function(e) e$estimate, double(1)),
    std.error = vapply(x, function(e) e$std.error, double(1)),
    conf.low = vapply(x, function(e) e$conf.low, double(1)),
    conf.high = vapply(x, function(e) e$conf.high, double(1))
  )
}

#' @export
print.wlt_survival <- function(x, ...) {
  print(wlt_tidy_survival(x))
  invisible(x)
}
