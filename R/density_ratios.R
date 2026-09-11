# Density-ratio (IPW) estimation, split by step type -- Section 5 of
# papers/ons_ls/notes/sparse_wave_lmtp_estimator.md.
#
#   Wave step (t = t_w):        joint treatment x censoring classifier, mirroring
#                                lmtp/R/density_ratios.R's stack_data()/estimate_density_ratios(),
#                                restricted to the K wave periods and using history_wave().
#   Pass-through step (else):   censoring-only classifier -- the held exposure column is left
#                                IDENTICAL between the natural and pseudo-shifted classes (no new
#                                treatment decision here), so the classifier has no exposure
#                                signal to exploit; if there's also no censoring variable, the
#                                ratio is fixed at exactly 1 without fitting anything (there is
#                                nothing left to distinguish the two classes on).
#
# Continuous/MTP-shift only (mtp = TRUE in lmtp's terms): no `followed_rule` branch, matching the
# project's scope decision (single continuous exposure per wave).

wlt_estimate_ratios_fold <- function(task, fold, learners_trt, control) {
  natural <- wlt_get_folded_data(task$data, task$folds, fold)

  ratios <- matrix(nrow = nrow(natural$valid), ncol = task$time_horizon)
  fits <- vector("list", task$time_horizon)

  for (t in seq_len(task$time_horizon)) {
    i_train <- task$observed(natural$train, t - 1) %and% task$is_at_risk(natural$train, t)
    cens_col <- if (!is.null(task$C)) task$C[t] else NULL

    if (task$is_wave(t)) {
      w <- task$wave_of(t)
      trt_col <- task$A[w]
      shifted_col <- task$shifted_A[w]
      hist_cols <- task$history_wave(w)

      shifted_half <- natural$train
      shifted_half[[trt_col]] <- natural$train[[shifted_col]]
      if (!is.null(cens_col)) shifted_half[[cens_col]] <- 1

      stacked <- rbind(natural$train, shifted_half)
      stacked$..wlt_stack_indicator <- rep(c(0, 1), each = nrow(natural$train))

      vars <- c("..wlt_id", hist_cols, trt_col, cens_col, "..wlt_stack_indicator")
      idx <- rep(i_train, 2)

      fit <- wlt_run_ensemble(stacked[idx, vars, drop = FALSE], "..wlt_stack_indicator",
                               learners_trt, "binomial", "..wlt_id", control$learners_trt_folds)
    } else if (is.null(cens_col)) {
      # No censoring and no new treatment decision at this step: ratio is 1 by construction.
      ratios[, t] <- 1
      fits[[t]] <- NULL
      next
    } else {
      held_col <- task$A_col_at(t)
      hist_cols <- c(task$W, task$L_at(t))

      shifted_half <- natural$train
      shifted_half[[cens_col]] <- 1
      # held_col intentionally left untouched in shifted_half: not a decision point.

      stacked <- rbind(natural$train, shifted_half)
      stacked$..wlt_stack_indicator <- rep(c(0, 1), each = nrow(natural$train))

      vars <- c("..wlt_id", hist_cols, held_col, cens_col, "..wlt_stack_indicator")
      idx <- rep(i_train, 2)

      fit <- wlt_run_ensemble(stacked[idx, vars, drop = FALSE], "..wlt_stack_indicator",
                               learners_trt, "binomial", "..wlt_id", control$learners_trt_folds)
    }

    fits[[t]] <- if (isTRUE(control$return_full_fits)) fit else fit$coef

    i_valid <- task$observed(natural$valid, t - 1) %and% task$is_at_risk(natural$valid, t)
    pred <- rep(-999, nrow(natural$valid))
    pred[i_valid] <- predict(fit, natural$valid[i_valid, , drop = FALSE])

    obs <- task$observed(natural$valid, t)
    at_risk <- task$is_at_risk(natural$valid, t)
    ratios[, t] <- (pred * obs * at_risk) / (1 - pmin(pred, 0.999))
  }

  list(ratios = ratios, fits = fits)
}

wlt_cf_density_ratios <- function(task, learners_trt, control) {
  fold_results <- vector("list", length(task$folds))
  for (fold in seq_along(task$folds)) {
    fold_results[[fold]] <- wlt_estimate_ratios_fold(task, fold, learners_trt, control)
  }
  ratios <- wlt_recombine(wlt_rbind_depth(fold_results, "ratios"), task$folds)
  ratios <- wlt_trim(ratios, control$trim)
  list(density_ratios = ratios, fits = lapply(fold_results, function(x) x$fits))
}
