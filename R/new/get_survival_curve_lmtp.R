### Name: get_survival_curve_lmtp
### Description: FUnction to estimate and extract counterfactual survival curves
### using modified treatment policies. Uses `lmtp` package.
### Author: CK
### Date created: 10-06-2026
### Date last modified: 10-06-2026

# Comments ---------------------------------------------------------------------

# Date should already be in required shape for lmtp functions - see package documentation
# Here, list_shift is a list of two shift functions, the first which will be used
# to define the first MTP and the second which will be used to define the second

# Function ---------------------------------------------------------------------

get_survival_curve_lmtp <- function(data,
                                    trt,
                                    outcomes,
                                    baseline = NULL,
                                    time_vary = NULL,
                                    cens = NULL,
                                    compete = NULL,
                                    list_shift = NULL,
                                    shift_vars = NULL,
                                    estimator,
                                    k = Inf,
                                    learners_outcome,
                                    learners_trt,
                                    folds = 10,
                                    censor_counts_threshold = 10,
                                    control = lmtp::lmtp_control(.learners_outcome_folds = 5,
                                                                 .learners_trt_folds = 5)){

  # Change 4: ranger with 250 trees
  learners_outcome <- sub("^SL\\.ranger$", "SL.ranger_250", learners_outcome)
  learners_trt <- sub("^SL\\.ranger$", "SL.ranger_250", learners_trt)

  # Make sure no unused factor levels in data
  data <- droplevels(data)
  
  # Append shift vars
  if(!is.null(shift_vars)) {
    extra <- as.data.frame(data[shift_vars])
    list_shift <- lapply(list_shift, function(f) {
      if(is.null(f)) return(NULL)
      function(data, trt) f(cbind(data, extra), trt)
    })
  }
  
  # Get counts of n_events by period
  n_events <- vapply(outcomes, function(col) sum(data[[col]] == 1, na.rm = TRUE), integer(1))
  
  # Extract first time period where n events > disclosure threshold (also necessary to prevent errors in lmtp function)
  t_events <- which(n_events >= censor_counts_threshold)
  start <- t_events[1]
  n_events_above_threshold <- n_events[t_events]
  
  if(!is.null(cens) && start > 1) data[[cens[start]]][data[[outcomes[start]]] %in% 1] <- 1
  if(!is.null(compete) && !is.null(cens) && start > 1) data[[cens[start]]][data[[compete[start]]] %in% 1] <- 1
  if (!is.null(compete) && start > 1) data[[outcomes[start]]][data[[compete[start]]] %in% 1 & is.na(data[[outcomes[start]]])] <- 0
  if(length(trt) > 1) trt <- trt[start:length(trt)]
  
  # Trim outcome and censoring indices to start in first event period
  outcomes <- outcomes[start:length(outcomes)]
  cens <- if(!is.null(cens)) cens[start:length(cens)] else NULL
  compete <- if(!is.null(compete)) compete[start:length(compete)] else NULL
  time_vary = if(!is.null(time_vary)) time_vary[start:length(time_vary)] else NULL
  
  # Get survival curves under both MTPs (R/speedup.R)
  if (length(trt) == 1 && is.null(time_vary) && estimator == "lmtp_tmle" && is.infinite(k)) {
    curves <- lmtp_survival_fast(data = data, trt = trt, outcomes = outcomes, baseline = baseline,
                                 cens = cens, compete = compete, shifts = list_shift,
                                 learners_outcome = learners_outcome, learners_trt = learners_trt,
                                 folds = folds, control = control)
  } else {
    curves <- lmtp_survival_pair(data = data, trt = trt, outcomes = outcomes, baseline = baseline,
                                 time_vary = time_vary, cens = cens, compete = compete,
                                 shifts = list_shift, estimator = estimator, k = k,
                                 learners_outcome = learners_outcome, learners_trt = learners_trt,
                                 folds = folds, control = control)
  }
  survival_curve_1 <- curves[[1]]
  survival_curve_2 <- curves[[2]]
  
  # Extract and bind results
  survival_curves <- dplyr::bind_rows(broom::tidy(survival_curve_1) %>% dplyr::mutate(mtp_id = 1, 
                                                                                      time = t_events, 
                                                                                      n_events = n_events_above_threshold),
                               broom::tidy(survival_curve_2) %>% dplyr::mutate(mtp_id = 2, 
                                                                               time = t_events, 
                                                                               n_events = n_events_above_threshold))

  # Get (pointwise) point estimate and CI for survival prob difference in each period (by convention,
  # use the first survival curve as the reference point - so generally this should be the
  # 'untreated state or baseline treatment)
  survival_diff <- lapply(seq_len(length(survival_curve_1)), 
                          
                          function(x){lmtp::lmtp_contrast(survival_curve_2[[x]], 
                                                          ref = survival_curve_1[[x]], 
                                                          type = "additive")[["estimates"]]}) %>%
    dplyr::bind_rows()
  
  return(list(survival_curves, survival_diff))
  
}