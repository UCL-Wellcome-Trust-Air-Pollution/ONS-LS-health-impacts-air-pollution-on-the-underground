### R script to speed up pipeline functions

# One density ratio fit per period and fold ------------------------------------

wlt_ratio_depends_on_shift <- function(task, t) task$is_wave(t)

wlt_ratio_unit <- function(task, fold, t, learners_trt, control, natural = NULL) {
  if (is.null(natural)) natural <- wlt_get_folded_data(task$data, task$folds, fold)
  i_train <- task$observed(natural$train, t - 1) %and% task$is_at_risk(natural$train, t)
  cens_col <- if (!is.null(task$C)) task$C[t] else NULL
  if(task$is_wave(t)) {
    w <- task$wave_of(t)
    trt_col <- task$A[w]
    vars <- c("..wlt_id", task$history_wave(w), trt_col, cens_col)
    nat <- natural$train[i_train, vars, drop = FALSE]
    shifted_half <- nat
    shifted_half[[trt_col]] <- natural$train[[task$shifted_A[w]]][i_train]
    if (!is.null(cens_col)) shifted_half[[cens_col]] <- 1
  } else if (is.null(cens_col)) {
    return(list(ratio = rep(1, nrow(natural$valid)), fit = NULL))
  } else {
    vars <- c("..wlt_id", task$W, task$L_at(t), task$A_col_at(t), cens_col)
    nat <- natural$train[i_train, vars, drop = FALSE]
    shifted_half <- nat
    shifted_half[[cens_col]] <- 1
  }
  stacked <- rbind(nat, shifted_half)
  stacked$..wlt_stack_indicator <- rep(c(0,1), each = nrow(nat))
  fit <- wlt_run_ensemble(stacked, "..wlt_stack_indicator",
                          learners_trt, "binomial", "..wlt_id", control$learners_trt_folds)
  i_valid <- task$observed(natural$valid, t - 1) %and% task$is_at_risk(natural$valid, t)
  pred <- rep(-999, nrow(natural$valid))
  pred[i_valid] <- predict(fit, natural$valid[i_valid, vars, drop = FALSE])
  obs <- task$observed(natural$valid, t)
  at_risk <- task$is_at_risk(natural$valid, t)
  list(ratio = (pred * obs * at_risk) / (1 - pmin(pred, 0.999)),
       fit = if (isTRUE(control$return_full_fits)) fit else fit$coef)
}

# Parallel map - one future per job --------------------------------------------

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

wlt_map <- function(X, FUN, cost = rep(1, length(X)), ..., learners = character(0)) {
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

# Survival curves for several MTPs at once -------------------------------------

wlt_dr_job <- function(job, masters, learners_trt, control) {
  wlt_ratio_unit(nasters[[max(job$arm, 1L)]], job$fold, job$t, learners_trt, control)
}

