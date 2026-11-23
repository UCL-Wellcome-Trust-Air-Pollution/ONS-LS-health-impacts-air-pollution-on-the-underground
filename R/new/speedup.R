### Name: speedup
### Description: Faster survival curves for get_survival_curve_lmtp() and
### get_survival_curve_sparse_lmtp(). Each period's density-ratio model is fit once (not once per
### truncated horizon), censoring-only periods are shared by the two MTPs, one cross-fitting split
### is used throughout, and every fit runs as its own future (longest first) under future::plan().

# Change 4: ranger with 250 trees, otherwise as SuperLearner::SL.ranger
SL.ranger_250 <- function(...) SuperLearner::SL.ranger(..., num.trees = 250)

# ---- one density-ratio fit: period t, fold v --------------------------------------------------

wlt_ratio_depends_on_shift <- function(task, t) task$is_wave(t)

wlt_ratio_unit <- function(task, fold, t, learners_trt, control, natural = NULL) {
  if (is.null(natural)) natural <- wlt_get_folded_data(task$data, task$folds, fold)
  i_train <- task$observed(natural$train, t - 1) %and% task$is_at_risk(natural$train, t)
  cens_col <- if (!is.null(task$C)) task$C[t] else NULL
  if (task$is_wave(t)) {
    w <- task$wave_of(t)
    trt_col <- task$A[w]
    vars <- c("..wlt_id", task$history_wave(w), trt_col, cens_col)
    nat <- natural$train[i_train, vars, drop = FALSE]
    shifted_half <- nat
    if(!is.factor(nat[[trt_col]])) shifted_half[[trt_col]] <- natural$train[[task$shifted_A[w]]][i_train]
    if (!is.null(cens_col)) shifted_half[[cens_col]] <- 1
  } else if (is.null(cens_col)) {
    return(list(ratio = rep(1, nrow(natural$valid)), fit = NULL))
  } else {
    vars <- c("..wlt_id", task$history_wave(task$wave_of(t)), task$A_col_at(t), cens_col)
    nat <- natural$train[i_train, vars, drop = FALSE]
    shifted_half <- nat
    shifted_half[[cens_col]] <- 1
  }
  stacked <- rbind(nat, shifted_half)
  stacked$..wlt_stack_indicator <- rep(c(0, 1), each = nrow(nat))
  fit <- wlt_run_ensemble(stacked, "..wlt_stack_indicator",
                          learners_trt, "binomial", "..wlt_id", control$learners_trt_folds)
  i_valid <- task$observed(natural$valid, t - 1) %and% task$is_at_risk(natural$valid, t)
  pred <- rep(-999, nrow(natural$valid))
  pred[i_valid] <- predict(fit, natural$valid[i_valid, vars, drop = FALSE])
  obs <- task$observed(natural$valid, t)
  at_risk <- task$is_at_risk(natural$valid, t)
  ratio <- (pred * obs * at_risk) / (1 - pmin(pred, 0.999))
  if(task$is_wave(t) && is.factor(nat[[trt_col]])) {
    a_t <- as.character(natural$train[[trt_col]])
    s_t <- as.character(natural$train[[task$shifted_A[w]]])
    a_v <- as.character(natural$valid[[trt_col]])
    ch <- !is.na(a_t) & a_t != s_t
    pairs <- unique(data.frame(from = a_t[ch], to = s_t[ch]))
    fac <- ifelse(a_v %in% pairs$from, 0, 1)
    for (k in seq_len(nrow(pairs))) {
      sub <- i_train & a_t %in% c(pairs$from[k], pairs$to[k])
      d <- natural$train[sub, c("..wlt_id", task$history_wave(w)), drop = FALSE]
      d$..wlt_y <- as.integer(a_t[sub] == pairs$from[k])
      f <- wlt_run_ensemble(d, "..wlt_y", learners_trt, "binomial", "..wlt_id", control$learners_trt_folds)
      need <- i_valid & a_v %in% pairs$to[k]
      p <- pmin(predict(f, natural$valid[need, , drop = FALSE]), 0.999)
      fac[need] <- fac[need] + p / (1-p)
    }
    ratio <- ratio * fac
  }
  list(ratio = ratio,
       fit = if (isTRUE(control$return_full_fits)) fit else fit$coef)
}

# ---- parallel map: one future per job, longest first, own RNG stream per job ---------------

wlt_globals <- function(env = environment(wlt_ratio_unit), learners = character(0)) {
  nms <- ls(env, all.names = TRUE)
  nms <- nms[grepl("^(wlt_|wave_lmtp_|WltTask$|%and%$|predict\\.wlt)", nms)]
  g <- mget(nms, envir = env)
  user <- c(learners, paste0("predict.", learners))
  user <- user[vapply(user, function(x) exists(x, envir = globalenv(), inherits = FALSE) &&
                        is.function(get(x, envir = globalenv())), TRUE)]
  c(g, mget(user, envir = globalenv()))
}

wlt_job_runner <- function(x, fun, g, pid, dots) {
  if (!identical(Sys.getpid(), pid)) {
    for (nm in names(g)) assign(nm, g[[nm]], envir = globalenv())
  }
  do.call(fun, c(list(x), dots))
}

wlt_map <- function(X, FUN, cost = rep(1, length(X)), ..., .learners = character(0)) {
  if (!length(X)) return(list())
  ord <- order(cost, decreasing = TRUE)
  g <- wlt_globals(learners = .learners)
  pid <- Sys.getpid()
  dots <- list(...)
  fs <- vector("list", length(X))
  for (k in seq_along(ord)) {
    fs[[k]] <- future::future(
      wlt_job_runner(x, fun, g, pid, dots),
      globals = list(wlt_job_runner = wlt_job_runner, x = X[[ord[k]]], fun = FUN, g = g,
                     pid = pid, dots = dots),
      packages = c("R6", "SuperLearner"), seed = TRUE
    )
  }
  res <- future::value(fs)
  out <- vector("list", length(X))
  out[ord] <- res
  out
}

# ---- survival curves for several MTPs at once ----------------------------------------------

wlt_dr_job <- function(job, masters, learners_trt, control) {
  wlt_ratio_unit(masters[[max(job$arm, 1L)]], job$fold, job$t, learners_trt, control)
}

wlt_horizon_task <- function(spec, Tp, fold_list) {
  active <- spec$wave_times <= Tp
  task <- WltTask$new(
    data = spec$data, wave_times = spec$wave_times[active], time_horizon = Tp,
    A = spec$A[active], outcome = spec$outcome[seq_len(Tp)],
    W = spec$W, L = if (is.null(spec$L)) NULL else spec$L[active],
    C = if (is.null(spec$C)) NULL else spec$C[seq_len(Tp)],
    D = if (is.null(spec$D)) NULL else spec$D[seq_len(Tp)],
    outcome_type = if (Tp == 1) "binomial" else "survival",
    id = spec$id, bounds = spec$bounds, folds = length(fold_list), weights = spec$weights
  )
  task$folds <- fold_list
  task
}

wlt_or_job <- function(job, spec, shifts, fold_list, learners_outcome, control) {
  task <- wlt_horizon_task(spec, job$Tp, fold_list)
  task$attach_shifted(shifts[[job$arm]])
  wlt_estimate_tmle_fold(task, job$fold, job$cum_ratios, learners_outcome, control)
}

wave_lmtp_survival_multi <- function(data, wave_times, A, outcome, shifts,
                                     W = NULL, L = NULL, C = NULL, D = NULL,
                                     id = NULL, bounds = NULL, folds = 10, weights = NULL,
                                     learners_trt = "SL.glm", learners_outcome = "SL.glm",
                                     control = wlt_control(), fold_list = NULL, raw = FALSE) {
  Tfull <- length(outcome)
  if (Tfull < 2) stop("wave_lmtp_survival_multi() needs at least 2 periods.")
  n_arms <- length(shifts)
  keep <- unique(c(id, W, unlist(L), A, outcome, C, D))
  data <- as.data.frame(data)[, keep, drop = FALSE]
  spec <- list(data = data, wave_times = wave_times, A = A, outcome = outcome, W = W, L = L,
               C = C, D = D, id = id, bounds = bounds, weights = weights)

  masters <- vector("list", n_arms)
  for (a in seq_len(n_arms)) {
    masters[[a]] <- WltTask$new(data = data, wave_times = wave_times, time_horizon = Tfull, A = A,
                                outcome = outcome, W = W, L = L, C = C, D = D,
                                outcome_type = "survival", id = id, bounds = bounds, folds = folds,
                                weights = weights)
    if (is.null(fold_list)) fold_list <- masters[[a]]$folds else masters[[a]]$folds <- fold_list
    masters[[a]]$attach_shifted(shifts[[a]])
  }
  m <- masters[[1]]
  n <- m$n

  # density ratios: one fit per (period, fold); per MTP only at wave periods
  dr_jobs <- list()
  for (t in seq_len(Tfull)) for (v in seq_along(fold_list)) {
    arms <- if (wlt_ratio_depends_on_shift(m, t)) seq_len(n_arms) else 0L
    for (a in arms) dr_jobs[[length(dr_jobs) + 1]] <- list(t = t, fold = v, arm = a)
  }
  dr_res <- wlt_map(dr_jobs, wlt_dr_job, cost = rep(1, length(dr_jobs)),
                    masters = masters, learners_trt = learners_trt, control = control,
                    .learners = learners_trt)
  raw_ratios <- replicate(n_arms, matrix(NA_real_, n, Tfull), simplify = FALSE)
  dr_fits <- replicate(n_arms, replicate(length(fold_list), vector("list", Tfull), simplify = FALSE), simplify = FALSE)
  for (k in seq_along(dr_jobs)) {
    j <- dr_jobs[[k]]
    vs <- fold_list[[j$fold]]$validation_set
    for (a in if (j$arm == 0L) seq_len(n_arms) else j$arm) {
      raw_ratios[[a]][vs, j$t] <- dr_res[[k]]$ratio
      if (!is.null(dr_res[[k]]$fit)) dr_fits[[a]][[j$fold]][[j$t]] <- dr_res[[k]]$fit
    }
  }
  rm(dr_res)
  ratios <- lapply(seq_len(n_arms), function(a) lapply(seq_len(Tfull), function(Tp) {
    wlt_trim(raw_ratios[[a]][, seq_len(Tp), drop = FALSE], control$trim)
  }))

  # backward recursion + targeting: one job per (MTP, horizon, fold)
  or_jobs <- list()
  for (a in seq_len(n_arms)) for (Tp in seq_len(Tfull)) {
    cum <- wlt_compute_weights(ratios[[a]][[Tp]], 1, Tp)
    for (v in seq_along(fold_list)) {
      or_jobs[[length(or_jobs) + 1]] <- list(arm = a, Tp = Tp, fold = v, cum_ratios = cum)
    }
  }
  or_res <- wlt_map(or_jobs, wlt_or_job, cost = vapply(or_jobs, function(j) j$Tp, 1),
                    spec = spec, shifts = shifts, fold_list = fold_list,
                    learners_outcome = learners_outcome, control = control,
                    .learners = learners_outcome)

  # assemble each (MTP, horizon) exactly as wave_lmtp_tmle() does
  task_lite <- list(id = m$id, weights = m$weights)
  out <- vector("list", n_arms)
  for (a in seq_len(n_arms)) {
    est <- vector("list", Tfull)
    for (Tp in seq_len(Tfull)) {
      ks <- which(vapply(or_jobs, function(j) j$arm == a && j$Tp == Tp, TRUE))
      natural <- matrix(NA_real_, n, Tp + 1)
      shifted <- natural
      fits <- vector("list", length(fold_list))
      for (k in ks) {
        vs <- fold_list[[or_jobs[[k]]$fold]]$validation_set
        natural[vs, ] <- or_res[[k]]$natural
        shifted[vs, ] <- or_res[[k]]$shifted
        fits[[or_jobs[[k]]$fold]] <- or_res[[k]]$fits
      }
      phi <- m$rescale(wlt_eif(ratios[[a]][[Tp]], shifted, natural))
      theta <- m$rescale(weighted.mean(shifted[, 1], m$weights))
      se <- wlt_influence_se(phi, theta, m$weights, m$id)
      e <- list(estimator = "TMLE", estimate = theta, std.error = se,
                conf.low = theta - qnorm(0.975) * se, conf.high = theta + qnorm(0.975) * se,
                eif = phi, outcome_reg = m$rescale(shifted), density_ratios = ratios[[a]][[Tp]],
                fits_outcome = fits, fits_trt = lapply(dr_fits[[a]], function(f) f[seq_len(Tp)]),
                outcome_type = if (Tp == 1) "binomial" else "survival",
                wave_times = wave_times[wave_times <= Tp], time_horizon = Tp, task = task_lite)
      class(e) <- "wlt_tmle"
      est[[Tp]] <- e
    }
    if (!raw) {
      est <- wlt_fix_surv_time1(est)
      est <- wlt_isotonic_projection(est)
      class(est) <- "wlt_survival"
    }
    out[[a]] <- est
  }
  out
}

# ---- lmtp: static analyses through the engine above ------------------------------------------

lmtp_finish_survival <- function(x) {
  t1 <- x[[1]]$estimate
  x[[1]]$estimate <- ife::ife(1 - t1@x, 1 - t1@eif, t1@weights, t1@id)
  iso <- isotone::gpava(seq_along(x), 1 - vapply(x, function(e) e$estimate@x, 1))
  for (i in seq_along(x)) {
    x[[i]]$estimate <- ife::ife(1 - iso$x[i], x[[i]]$estimate@eif,
                                x[[i]]$estimate@weights, x[[i]]$estimate@id)
  }
  class(x) <- "lmtp_survival"
  x
}

lmtp_survival_fast <- function(data, trt, outcomes, baseline = NULL, cens = NULL, compete = NULL,
                               shifts, id = NULL, learners_outcome = "SL.glm",
                               learners_trt = "SL.glm", folds = 10, weights = NULL,
                               control = lmtp::lmtp_control()) {
  ctrl <- wlt_control(trim = control$.trim,
                      learners_trt_folds = control$.learners_trt_folds,
                      learners_outcome_folds = control$.learners_outcome_folds)
  shift_label <- vapply(shifts, function(s) paste(deparse(s), collapse = " "), "")
  shifts <- lapply(shifts, function(s) if (is.null(s)) function(data, trt) data[[trt]] else s)
  raw <- wave_lmtp_survival_multi(
    data = data, wave_times = 1, A = trt, outcome = outcomes, shifts = shifts,
    W = baseline, L = NULL, C = cens, D = compete, id = id, folds = folds, weights = weights,
    learners_trt = learners_trt, learners_outcome = learners_outcome, control = ctrl, raw = TRUE
  )
  lapply(seq_along(raw), function(a) {
    lmtp_finish_survival(lapply(raw[[a]], function(e) {
      out <- list(estimator = "TMLE",
                  estimate = ife::ife(e$estimate, e$eif, e$task$weights, as.character(e$task$id)),
                  shift = shift_label[a], outcome_reg = e$outcome_reg,
                  density_ratios = e$density_ratios, fits_m = e$fits_outcome,
                  fits_r = e$fits_trt, outcome_type = "binomial")
      class(out) <- "lmtp"
      out
    }))
  })
}

# ---- lmtp: sequential analyses, both MTPs' horizons in one longest-first queue ----------------

lmtp_survival_pair <- function(data, trt, outcomes, baseline = NULL, time_vary = NULL,
                               cens = NULL, compete = NULL, shifts,
                               estimator = c("lmtp_tmle", "lmtp_sdr"), k = Inf, mtp = TRUE,
                               id = NULL, learners_outcome = "SL.glm", learners_trt = "SL.glm",
                               folds = 10, weights = NULL, control = lmtp::lmtp_control()) {
  estimator <- match.arg(estimator)
  est_fun <- if (estimator == "lmtp_tmle") lmtp::lmtp_tmle else lmtp::lmtp_sdr
  user_learners <- wlt_globals(learners = c(learners_outcome, learners_trt))
  user_learners <- user_learners[names(user_learners) %in% c(learners_outcome, learners_trt,
                                   paste0("predict.", c(learners_outcome, learners_trt)))]
  Tn <- length(outcomes)
  jobs <- expand.grid(time = seq_len(Tn), arm = seq_along(shifts))
  jobs <- jobs[order(-jobs$time, jobs$arm), ]
  fs <- vector("list", nrow(jobs))
  for (r in seq_len(nrow(jobs))) {
    time <- jobs$time[r]
    args <- list(data = data, baseline = baseline, shift = shifts[[jobs$arm[r]]], shifted = NULL,
                 k = k, mtp = mtp, id = id, learners_outcome = learners_outcome,
                 learners_trt = learners_trt, folds = folds, weights = weights, control = control)
    args$trt <- if (length(trt) > 1) trt[seq_len(time)] else trt
    if (length(time_vary) == 1) args$time_vary <- time_vary
    if (length(time_vary) > 1) args$time_vary <- time_vary[seq_len(time)]
    args$outcome <- outcomes[seq_len(time)]
    args$cens <- cens[seq_len(time)]
    args$compete <- compete[seq_len(time)]
    args$outcome_type <- ifelse(time == 1, "binomial", "survival")
    fs[[r]] <- future::future({
      for (nm in names(user_learners)) assign(nm, user_learners[[nm]], envir = globalenv())
      do.call(est_fun, args)
    }, globals = list(user_learners = user_learners, est_fun = est_fun, args = args),
    packages = c("lmtp", "SuperLearner"), seed = TRUE)
  }
  vals <- future::value(fs)
  lapply(seq_along(shifts), function(a) {
    rows <- which(jobs$arm == a)
    lmtp_finish_survival(vals[rows][order(jobs$time[rows])])
  })
}
