### Name: get_results_bootstrap_nonparametric_survival_curve_multi_wave
### Description: Function to estimate nonparametric survival curves in bootstrap
### samples with multiple Census waves, and also return final period risk difference for inference
### Author: CK
### Date created: 01-09-2025
### Date last modified: 01-09-2025

# Comments ---------------------------------------------------------------------

# Basically a wrapper function to 'make_data_underground_train_multi_wave_ipw' and
# 'nonparametric_survival_curve_multi_wave' which generates survival curves and final period
# risk differences in bootstrapped samples, which can be used for plotting uncertainty
# or for inference on the final period risk difference. The true data is also included in
# the bootstrapped samples and is distinguished by id == 'Apparent' in the final dataframe

# Function ---------------------------------------------------------------------

# @ param 'list_data_bootstrap' - list of bootstrapped dataframes to pass to the function
# @ param 'weighted' - logical variable specifying whether the user wants to estimate IPW or use uniform weights 
# @ param 'time_var' - the censoring time variable
# @ param 'event_var' - the event indicator variable (binary 0/1)
# @ param 'exposure_var' - unquoted string specifying the exposure variable to predict
# @ param 't_start' - numeric indicating first time period (should be 0 if centred)
# @ param 't_end' - numeric indicating final time period
# @ param 'predictors' - vector of quoted strings specifying the predictions to select
# @ param 'method' - the method to pass to caret::train (see package documantation for supported methods)
# @ param 'train_test_split' - numeric variable specifying proportion of data to use for training (default = 0.8)
# @ param 'n_folds' - number of folds for cross-validation (default = 10)
# @ param 'stabilise_ipw' - logical statement to estimate stabilised or unstabilised IPW (default = TRUE)
# @ param 'censor_counts_threshold' - threshold below which to censor survival curve data (default is 10)
# @ param 'aggregate_across_years' - logical variable specifying whether to aggregate survival curve across years
# @ param 'n_years_to_aggregate' - number of years to aggregate over (must be specified if 'aggregate_over_years' is TRUE)
# @ return 'results' - dataframe indexed by id variable with estimated survival curves and final period risk difference in the bootstrapped samples

get_results_bootstrap_nonparametric_survival_curve_multi_wave <- function(list_data_bootstrap,
                                                                          weighted,
                                                                          id_var,
                                                                          time_var,
                                                                          event_var,
                                                                          exposure_var,
                                                                          t_start,
                                                                          t_end,
                                                                          predictors = NULL,
                                                                          method = NULL,
                                                                          train_test_split = 0.8,
                                                                          n_folds = 10,
                                                                          stabilise_ipw = TRUE,
                                                                          censor_counts_threshold = 10,
                                                                          aggregate_across_years,
                                                                          n_years_to_aggregate,
                                                                          ...){
  
  # Use rlang to ensym character variables passed to function, to use in non-standard
  #evaluation
  time_var <- ensym(time_var)
  event_var <- ensym(event_var)
  exposure_var <- ensym(exposure_var)
  id_var <- ensym(id_var)
  
  # Select relevant variables to pass to future_map
  list_data_bootstrap_filtered <- lapply(list_data_bootstrap, function(data)
    
    data %>% select(!!time_var, !!event_var, !!id_var, starts_with(as.character(exposure_var)), starts_with("ipw"))
    
  )
  
  # Generate survival curves using future_map. If 'weighted' == TRUE then estimate
  # inverse probability weights first then construct survival curves. If
  # weighted == 'FALSE' then construct survival curves directly
  if(weighted == TRUE){
    
    results <- future_map(list_data_bootstrap_filtered, .options = furrr_options(seed = TRUE, 
                                                      packages = c("rlang", "stringr", "dplyr"), 
                                                      globals = list(nonparametric_survival_curve_multi_wave = nonparametric_survival_curve_multi_wave)),
                          
                          function(data){
                            
                            # Get non-parametric survival curve
                            tbl_survival <- nonparametric_survival_curve_multi_wave(data = data,
                                                                                    id_var = !!id_var,
                                                                         time_var = !!time_var,
                                                                         event_var = !!event_var,
                                                                         exposure_var = !!exposure_var,
                                                                         t_start = t_start,
                                                                         t_end = t_end,
                                                                         weighted = TRUE,
                                                                         ipw_var = ipw,
                                                                         censor_counts_threshold = censor_counts_threshold,
                                                                         aggregate_across_years = aggregate_across_years,
                                                                         n_years_to_aggregate = n_years_to_aggregate)
                            
                          })
    
  } else if(weighted == FALSE){
    
    results <- future_map(list_data_bootstrap_filtered, .options = furrr_options(seed = TRUE, 
                                                      packages = c("rlang", "stringr", "dplyr"),
                                                      globals = list(nonparametric_survival_curve_multi_wave = nonparametric_survival_curve_multi_wave)),
                          
                          function(data){
                            
                            # Get non-parametric survival curve
                            tbl_survival <- nonparametric_survival_curve_multi_wave(data = data,
                                                                                    id_var = !!id_var,
                                                                                    time_var = !!time_var,
                                                                                    event_var = !!event_var,
                                                                                    exposure_var = !!exposure_var,
                                                                                    t_start = t_start,
                                                                                    t_end = t_end,
                                                                                    weighted = FALSE,
                                                                                    ipw_var = ipw,
                                                                                    censor_counts_threshold = censor_counts_threshold,
                                                                                    aggregate_across_years = aggregate_across_years,
                                                                                    n_years_to_aggregate = n_years_to_aggregate)
                            
                          })
  }
  
  # Join IDs to output dataframes and unlist into single dataframe
  results <- imap(results, ~ .x %>% mutate(id = .y)) %>% bind_rows()
  
  # Generate new column capturing the final period risk difference (arrange by time, treatment variable, and bootstrap replication
  # so only need to take the last value for survival_prob and subtract the second-last)
  results <- results %>% 
    
    arrange(id, t, {{exposure_var}}) %>%
    
    mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
                                .by = id) 
  
}