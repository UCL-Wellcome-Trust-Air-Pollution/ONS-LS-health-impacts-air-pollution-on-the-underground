# WltTask: the data structure for the sparse-wave / fine-grid estimator.
# Modeled on lmtp's LmtpTask/LmtpVars (lmtp/R/Task.R, lmtp/R/Vars.R), adapted so that
# exposure/time-varying covariates are supplied only at the K real wave columns, while
# censoring/at-risk/outcome indicators are supplied at every one of the T fine-grid periods.
# See papers/ons_ls/notes/sparse_wave_lmtp_estimator.md, Section 2, for the notation this
# implements (K waves, T fine periods, ell(t)/wave_of(), tau(t)/elapsed()).
#
# `observed()`, `is_competing_risk_free()`, `is_outcome_free()`, `is_at_risk()` are unchanged
# from lmtp/R/Task.R:63-120 -- these are fine-grid already in stock lmtp and need no adaptation.

WltTask <- R6::R6Class("WltTask",
  public = list(
    data = NULL,
    id = NULL,
    n = NULL,
    W = NULL,
    L = NULL,
    A = NULL,
    C = NULL,
    D = NULL,
    N = NULL,
    Y = NULL,
    wave_times = NULL,
    K = NULL,
    time_horizon = NULL,
    survival = NULL,
    family_type = NULL,
    folds = NULL,
    weights = NULL,
    shifted_A = NULL,

    #' @param data wide-format data.frame: baseline W, wave-indexed L/A, fine-indexed C/D/outcome.
    #' @param wave_times integer vector of the K real measurement occasions (e.g. c(1, 11, 21)).
    #' @param time_horizon T, the length of the fine outcome grid.
    #' @param A character vector, length K: exposure column name at each wave.
    #' @param outcome character vector: single column name (binomial/continuous), or length
    #'   `time_horizon` (survival: intermediate outcome-free indicators N_1..N_{T-1} followed by
    #'   the terminal event indicator Y_T). Survival coding convention matches lmtp: 1 = event
    #'   occurred by that period, 0 = event-free -- internally converted to lmtp's "event-free"
    #'   coding used by is_outcome_free().
    #' @param W character vector of baseline covariate names, or NULL.
    #' @param L list, length K: time-varying covariate names introduced at each wave, or NULL.
    #' @param C character vector, length `time_horizon`: observed/uncensored indicator (1 =
    #'   still observed) at each fine period, or NULL if no censoring.
    #' @param D character vector, length `time_horizon`: competing-risk indicator at each fine
    #'   period, or NULL.
    initialize = function(data, wave_times, time_horizon, A, outcome,
                           W = NULL, L = NULL, C = NULL, D = NULL,
                           outcome_type = c("survival", "binomial", "continuous"),
                           id = NULL, bounds = NULL, folds = 10, weights = NULL) {
      outcome_type <- match.arg(outcome_type)

      if (length(A) != length(wave_times)) stop("`A` must have one column per wave_times entry.")
      if (!is.null(L) && length(L) != length(wave_times)) stop("`L` must have one entry per wave_times entry (use NULL for waves with no new covariates).")
      if (any(diff(wave_times) <= 0)) stop("`wave_times` must be strictly increasing.")
      if (wave_times[1] > 1) stop("`wave_times[1]` must be <= 1: every fine period 1..time_horizon needs a governing wave.")
      if (max(wave_times) > time_horizon) stop("`wave_times` cannot exceed `time_horizon`.")

      self$data <- as.data.frame(data)
      self$n <- nrow(self$data)
      self$W <- W
      self$L <- if (is.null(L)) vector("list", length(wave_times)) else L
      self$A <- A
      self$C <- C
      self$D <- D
      self$wave_times <- wave_times
      self$K <- length(wave_times)
      self$time_horizon <- time_horizon
      self$survival <- outcome_type == "survival"
      self$family_type <- if (outcome_type %in% c("binomial", "survival")) "binomial" else "continuous"

      if (self$survival) {
        if (length(outcome) != time_horizon) stop("For outcome_type = 'survival', `outcome` must have length `time_horizon` (intermediate N's + terminal Y).")
        self$Y <- outcome[time_horizon]
        self$N <- if (time_horizon > 1) outcome[seq_len(time_horizon - 1)] else NULL
        for (col in outcome) {
          x <- self$data[[col]]
          self$data[[col]] <- ifelse(x == 0, 1, ifelse(x == 1, 0, NA))
        }
      } else {
        if (length(outcome) != 1) stop("For outcome_type != 'survival', `outcome` must be a single column name.")
        self$Y <- outcome
        self$N <- NULL
      }

      self$id <- if (is.null(id)) seq_len(self$n) else self$data[[id]]
      self$data$..wlt_id <- self$id
      self$data <- wlt_fix_censoring_ind(self$data, self$C)

      if (is.null(bounds)) {
        private$bounds <- if (self$family_type == "binomial") c(0, 1) else range(self$data[[self$Y]], na.rm = TRUE)
      } else {
        private$bounds <- bounds
      }
      if (self$family_type == "continuous") {
        self$data[[self$Y]] <- self$scale(self$data[[self$Y]])
      }

      self$weights <- if (is.null(weights)) rep(1, self$n) else weights / mean(weights)
      self$folds <- private$make_task_folds(folds)
    },

    scale = function(x) (x - private$bounds[1]) / (private$bounds[2] - private$bounds[1]),
    rescale = function(x) (x * (private$bounds[2] - private$bounds[1])) + private$bounds[1],

    is_wave = function(t) t %in% self$wave_times,
    wave_of = function(t) max(which(self$wave_times <= t)),
    elapsed = function(t) t - self$wave_times[self$wave_of(t)],
    A_col_at = function(t) self$A[self$wave_of(t)],
    L_at = function(t) self$L[[self$wave_of(t)]],
    shifted_col_at = function(t) self$shifted_A[self$wave_of(t)],

    # Computes A_w - delta (or whatever `shift_fn` implements) at each wave and appends it as a
    # new column, one per wave, to self$data. Called once by the top-level estimator before
    # cross-fitting starts, mirroring lmtp's make_shifted()/shift_trt_character() but scoped to
    # the K wave columns only -- no fine-grid duplication needed (see notes doc, Section 1).
    attach_shifted = function(shift_fn) {
      self$shifted_A <- character(self$K)
      for (w in seq_len(self$K)) {
        col <- paste0("..wlt_shifted_", self$A[w])
        self$data[[col]] <- shift_fn(self$data, self$A[w])
        self$shifted_A[w] <- col
      }
      invisible(self)
    },

    # Parents of A_w: W, L_1, A_1, ..., L_{w-1}, A_{w-1}, L_w -- matches lmtp/R/Vars.R history("A", w).
    history_wave = function(w) {
      parts <- list(self$W)
      if (w > 1) {
        for (j in seq_len(w - 1)) parts <- c(parts, list(self$L[[j]]), list(self$A[j]))
      }
      parts <- c(parts, list(self$L[[w]]))
      unlist(parts)
    },

    observed = function(data, time) {
      if (is.null(self$C)) return(rep(TRUE, nrow(data)))
      if (time == 0) return(rep(TRUE, nrow(data)))
      data[[self$C[time]]] == 1
    },
    is_competing_risk_free = function(data, time) {
      if (time > self$time_horizon) return(rep(TRUE, nrow(data)))
      if (time == 0) return(rep(TRUE, nrow(data)))
      if (is.null(self$D)) return(rep(TRUE, nrow(data)))
      data[[self$D[time]]] == 0
    },
    is_outcome_free = function(data, time) {
      if (time > self$time_horizon) return(rep(TRUE, nrow(data)))
      if (is.null(self$N)) return(rep(TRUE, nrow(data)))
      if (time == 0) return(rep(TRUE, nrow(data)))
      data[[self$N[time]]] == 1 & !is.na(data[[self$N[time]]])
    },
    is_at_risk = function(data, time) {
      if (time > self$time_horizon) return(rep(TRUE, nrow(data)))
      if (is.null(self$N) && is.null(self$D)) return(rep(TRUE, nrow(data)))
      self$is_competing_risk_free(data, time - 1) & self$is_outcome_free(data, time - 1)
    }
  ),
  private = list(
    bounds = NULL,
    make_task_folds = function(V) {
      if (length(unique(self$id)) == self$n && self$family_type == "binomial") {
        strata <- self$data[[self$Y]]
        strata[is.na(strata)] <- 2
        folds <- wlt_make_folds(self$data, V = V, strata_ids = strata)
      } else {
        folds <- wlt_make_folds(self$data, V = V, cluster_ids = self$id)
      }
      if (V > 1) return(folds)
      folds[[1]]$training_set <- folds[[1]]$validation_set
      folds
    }
  )
)
