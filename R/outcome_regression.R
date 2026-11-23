# Outcome regression + TMLE targeting (backward recursion) -- Section 6 of
# papers/ons_ls/notes/sparse_wave_lmtp_estimator.md.
#
# Mirrors lmtp/R/tmle.R:estimate_tmle()/cf_tmle() step for step, with one branch point: at a
# wave step the live decision variable is A_w (predicted at natural vs. shifted A_w); at a
# pass-through step it's the held exposure column for that block (predicted at its natural vs.
# shifted value). The targeting step itself (wlt_fluc()/wlt_update()) doesn't need to know which
# branch produced its inputs.
#
# `..wlt_stack_indicator`-style column list construction and the `i`/`ip`/`iv` risk-set
# distinctions (fit vs. predict eligibility) are exactly lmtp's: `i` requires observed at t
# (needed to fit at this step); `ip`/`iv` require only observed at t-1 (entering the period),
# so a subject censored exactly at t still gets a prediction carried forward -- censoring's
# effect on the estimate comes through the weight, not through zeroing predictions early.

wlt_estimate_tmle_fold <- function(task, fold, density_ratios_cum, learners_outcome, control) {
  natural <- wlt_get_folded_data(task$data, task$folds, fold)
  dr_train <- wlt_get_folded_data(density_ratios_cum, task$folds, fold)$train
  weights <- task$weights[task$folds[[fold]]$training_set]

  Tt <- task$time_horizon
  pred_natural_train <- matrix(nrow = nrow(natural$train), ncol = Tt + 1)
  pred_shifted_train <- pred_natural_train
  pred_natural_valid <- matrix(nrow = nrow(natural$valid), ncol = Tt + 1)
  pred_shifted_valid <- pred_natural_valid

  pred_shifted_valid[, Tt + 1] <- natural$valid[[task$Y]]

  fits <- vector("list", Tt)

  for (t in rev(seq_len(Tt))) {
    y1 <- task$is_outcome_free(natural$train, t - 1)
    d0 <- task$is_competing_risk_free(natural$train, t - 1)
    c1 <- task$observed(natural$train, t)
    i <- c1 %and% (y1 & d0)

    if (task$is_wave(t)) {
      w <- task$wave_of(t)
      hist_cols <- task$history_wave(w)
    } else {
      hist_cols <- task$history_wave(task$wave_of(t))
    }
    A_t <- task$A_col_at(t)
    shifted_col <- task$shifted_col_at(t)
    if(!task$is_wave(t)) shifted_col <- A_t

    vars <- c("..wlt_id", hist_cols, A_t, task$Y)
    fam <- if (t != Tt) "continuous" else task$family_type

    fit <- wlt_run_ensemble(natural$train[i, vars, drop = FALSE], task$Y, learners_outcome,
                             fam, "..wlt_id", control$learners_outcome_folds)
    fits[[t]] <- if (isTRUE(control$return_full_fits)) fit else fit$coef

    cp1 <- task$observed(natural$train, t - 1)
    y1v <- task$is_outcome_free(natural$valid, t - 1)
    d0v <- task$is_competing_risk_free(natural$valid, t - 1)
    cp1v <- task$observed(natural$valid, t - 1)

    ip <- cp1 %and% (y1 & d0)
    iv <- cp1v %and% (y1v & d0v)

    under_shift_train <- natural$train[ip, c("..wlt_id", hist_cols), drop = FALSE]
    under_shift_train[[A_t]] <- natural$train[ip, shifted_col]

    pred_natural_train[ip, t] <- predict(fit, natural$train[ip, , drop = FALSE], 1e-05)
    pred_shifted_train[ip, t] <- predict(fit, under_shift_train, 1e-05)

    under_shift_valid <- natural$valid[iv, c("..wlt_id", hist_cols), drop = FALSE]
    under_shift_valid[[A_t]] <- natural$valid[iv, shifted_col]

    pred_natural_valid[iv, t] <- predict(fit, natural$valid[iv, , drop = FALSE], 1e-05)
    pred_shifted_valid[iv, t] <- predict(fit, under_shift_valid, 1e-05)

    # Section 6.a targeting step: logistic fluctuation weighted by the cumulative combined ratio.
    fluc_fit <- wlt_fluc(natural$train[i, task$Y], pred_natural_train[i, t], dr_train[i, t] * weights[i])

    natural$train[ip, task$Y] <- wlt_update(fluc_fit, pred_shifted_train[ip, t])

    pred_natural_valid[iv, t] <- wlt_update(fluc_fit, pred_natural_valid[iv, t])
    pred_shifted_valid[iv, t] <- wlt_update(fluc_fit, pred_shifted_valid[iv, t])

    # Boundary handling for subjects who already had the event / a competing event by t-1
    # (matches lmtp/R/tmle.R:86-92 exactly).
    natural$train[which(!y1), task$Y] <- 0
    natural$train[which(!d0), task$Y] <- 1

    pred_natural_valid[which(!y1v), t] <- 0
    pred_natural_valid[which(!d0v), t] <- 1
    pred_shifted_valid[which(!y1v), t] <- 0
    pred_shifted_valid[which(!d0v), t] <- 1
  }

  list(natural = pred_natural_valid, shifted = pred_shifted_valid, fits = fits)
}

wlt_cf_tmle <- function(task, density_ratios, learners_outcome, control) {
  cum_ratios <- wlt_compute_weights(density_ratios, 1, task$time_horizon)
  fold_results <- vector("list", length(task$folds))
  for (fold in seq_along(task$folds)) {
    fold_results[[fold]] <- wlt_estimate_tmle_fold(task, fold, cum_ratios, learners_outcome, control)
  }
  list(
    natural = wlt_recombine(wlt_rbind_depth(fold_results, "natural"), task$folds),
    shifted = wlt_recombine(wlt_rbind_depth(fold_results, "shifted"), task$folds),
    fits = lapply(fold_results, function(x) x$fits)
  )
}
