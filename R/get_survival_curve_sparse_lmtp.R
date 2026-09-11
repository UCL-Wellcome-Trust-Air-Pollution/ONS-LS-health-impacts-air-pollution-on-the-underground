### Name: get_survival_curve_sparse_lmtp
### Description: FUnction to estimate and extract counterfactual survival curves
### using modified treatment policies. Custom implementation of LMTP machinery for
### sparse interventions - i.e. interventions which occur only at specific time points
### Author: CK
### Date created: 15-08-2026
### Date last modified: 15-08-2026

# Comments ---------------------------------------------------------------------

# Date should already be in required shape for lmtp functions - see package documentation
# Here, list_shift is a list of two shift functions, the first which will be used
# to define the first MTP and the second which will be used to define the second

# Function ---------------------------------------------------------------------

get_survival_curve_sparse_lmtp <- function(data,
                                           wave_times,
                                           time_horizon,
                                           A,
                                           outcome,
                                           list_shift,
                                           W,
                                           L,
                                           C,
                                           D = NULL,
                                           folds,
                                           learners_trt,
                                           learners_outcome,
                                           censor_counts_threshold = 10){
  
  # Make sure no unused factor levels in data
  data <- droplevels(data)
  
  # Get counts of n_events by period
  n_events <- vapply(outcome, function(col) sum(data[[col]] == 1, na.rm = TRUE), integer(1))
  
  # Extract first time period where n events > disclosure threshold (also necessary to prevent errors in lmtp function)
  t_events <- which(n_events >= censor_counts_threshold)
  start <- t_events[1]
  n_events_above_threshold <- n_events[t_events]
  
  # Trim outcome and censoring indices to start in first event period
  first_wave_idx <- max(which(wave_times <= start))
  keep_waves <- first_wave_idx:length(wave_times)
  A <- A[keep_waves]
  L <- L[keep_waves]
  wave_times <- wave_times[keep_waves] - start + 1
  wave_times[1] <- 1
  outcome <- outcome[start:length(outcome)]
  C <- if(!is.null(C)) C[start:length(C)] else NULL
  D <- if(!is.null(D)) D[start:length(D)] else NULL
  
  # Get survival curve under first MTP
  survival_curve_1 <- wave_lmtp_survival(data = data,
                                     wave_times = wave_times,
                                     A = A,
                                     outcome = outcome,
                                     shift = list_shift[[1]],
                                     W = W,
                                     L= L,
                                     C = C,
                                     D = D,
                                     folds = folds,
                                     learners_trt = learners_trt,
                                     learners_outcome = learners_outcome)
  
  # Get survival curve under second MTP
  survival_curve_2 <- wave_lmtp_survival(data = data,
                                     wave_times = wave_times,
                                     A = A,
                                     outcome = outcome,
                                     shift = list_shift[[2]],
                                     W = W,
                                     L= L,
                                     C = C,
                                     D = D,
                                     folds = folds,
                                     learners_trt = learners_trt,
                                     learners_outcome = learners_outcome)
  
  # Extract and bind survival curves
  survival_curves <- dplyr::bind_rows(wlt_tidy_survival(survival_curve_1) %>% dplyr::mutate(mtp_id = 1, 
                                                                                            time = t_events, 
                                                                                            n_events = n_events_above_threshold),
                                      wlt_tidy_survival(survival_curve_2) %>% dplyr::mutate(mtp_id = 2, 
                                                                                            time = t_events, 
                                                                                            n_events = n_events_above_threshold))
  
  # Get (pointwise) point estimate and CI for survival prob difference in each period (by convention,
  # use the first survival curve as the reference point - so generally this should be the
  # 'untreated state or baseline treatment)
  survival_diff <- wave_lmtp_contrast(survival_curve_2, survival_curve_1, type = "additive")
  
  return(list(survival_curves, survival_diff))
  
}