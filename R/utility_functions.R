### Name: utility_functions
### Description: List of utility functions
### Author: CK
### Date created: 04-08-2025
### Date last modified: 04-08-2025

# Comments ---------------------------------------------------------------------

# Utility functions for general use in the analysis pipeline

# Functions --------------------------------------------------------------------

# Function to generate dataframe of output from 'bootstrap_statistic_parallel' function for plotting

make_dataframe_bootstrap_output_to_plot <- function(list_bootstrap_statistics){
  
  # Within each set of output from bootstrap statistic function, bind elements
  # together to generate a dataframe
  list_tibbles <- lapply(list_bootstrap_statistics, function(x){
    tibble <- tibble(point_estimate = x$point_estimate,
                     bootstrap_replications = as.numeric(x$bootstrap_replications),
                     lower_ci_lim = x$lower_ci_lim,
                     upper_ci_lim = x$upper_ci_lim)
  })
  
  # Generate final merged tibble
  tibble_out <- bind_rows(list_tibbles)
  
  return(tibble_out)
  
}

# Function to censor cells in gtsummary table based on cutoff to avoid statistical disclosure
censor_n <- function(x, cutoff = 10){
  
  n <- as.numeric(str_extract(x, "^[^ ]+"))
  
  ifelse(!is.na(n) & n < cutoff, "-", x)
  
  }

# Function to run static IPW estimator using different sets of predictors and store resulting final period risk difference in new dataframe

get_survival_prob_difference_final_period_alternative_ipw <- function(list_data_bootstrap,
                                                                      time_var,
                                                                      event_var,
                                                                      exposure_var,
                                                                      t_start,
                                                                      t_end,
                                                                      predictors = c("sex", 
                                                                                     "ethnicity", 
                                                                                     "tenure", 
                                                                                     "distance_to_work", 
                                                                                     "long_term_illness",
                                                                                     "car_access",
                                                                                     "econ_activity",
                                                                                     "social_class", 
                                                                                     "marital_status", 
                                                                                     "pm25_a_mid",
                                                                                     "age"),
                                                                      method,
                                                                      aggregate_across_years,
                                                                      n_years_to_aggregate,
                                                                      ...){
  
  # Generate list containing original predictors + LOO vectors of predictors to generate IPW
  list_predictors_loo <- c(list(predictors), lapply(seq_along(predictors), function(k) predictors[-k]))
  
  # Get vector of omitted LOO predictors to use as names in resulting dataframe (first element is 'none' because we use the original predictors)
  loo_covariate <- c("none", predictors)
  
  # Get final period risk difference for each set of predictors
  results_survival_prob_diff_final_period <- map(list_predictors_loo, function(predictors){
    
    list_data_ipw <- future_map(list_data_bootstrap, .options = furrr_options(seed = TRUE),
                                
                                function(data){
                                  
                                  data_ipw <- estimate_inverse_probability_weights(data = data,
                                                                                   exposure_var = underground,
                                                                                   predictors = predictors,
                                                                                   method = "glmnet",
                                                                                   train_test_split = 0.8,
                                                                                   n_folds = 10,
                                                                                   parallelise = FALSE,
                                                                                   stabilise_ipw = TRUE,
                                                                                   family = "binomial")
                                  
                                  return(data_ipw)
                                  
                                })
                                                          
                                                          results_bootstrap_survival_curve <- get_results_bootstrap_nonparametric_survival_curve(
                                                            list_data_bootstrap = list_data_ipw,
                                                            weighted = TRUE,
                                                            time_var = {{time_var}},
                                                            event_var = {{event_var}},
                                                            exposure_var = {{exposure_var}},
                                                            t_start = t_start,
                                                            t_end = t_end,
                                                            predictors = predictors,
                                                            method = method,
                                                            aggregate_across_years = aggregate_across_years,
                                                            n_years_to_aggregate = n_years_to_aggregate,
                                                            ...)
                                                          
                                                          # Get point estimate for final period risk difference from original sample
                                                          survival_prob_difference_point_estimate <- results_bootstrap_survival_curve %>% 
                                                            filter(id == "Apparent") %>%
                                                            summarise(survival_prob_difference_final_period = mean(survival_prob_difference_final_period)) %>%
                                                            pull(survival_prob_difference_final_period)
                                                          
                                                          # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
                                                          delta_survival_prob_difference_final_period <- results_bootstrap_survival_curve %>%
                                                            filter(id != "Apparent") %>%
                                                            summarise(survival_prob_difference_final_period = mean(survival_prob_difference_final_period),
                                                                      .by = id) %>%
                                                            mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate) %>%
                                                            arrange(survival_prob_difference_final_period) %>%
                                                            pull(survival_prob_difference_final_period)
                                                          
                                                          # Extract lower and upper critical values (defined exactly as 25th and 975th values in ordered list,
                                                          # since we did 999 bootstraps :) )
                                                          delta_25 <- delta_survival_prob_difference_final_period[25]
                                                          delta_975 <- delta_survival_prob_difference_final_period[975] 
                                                          
                                                          # Get upper and lower bounds on the confidence interval for the final period risk difference
                                                          ci_lower_bound <- survival_prob_difference_point_estimate - delta_975
                                                          ci_upper_bound <- survival_prob_difference_point_estimate - delta_25
                                                          
                                                          # Bind point estimate, ci_lower_bound, and ci_upper_bound together
                                                          results <- c(survival_prob_difference_point_estimate, ci_lower_bound, ci_upper_bound)
                                                          
                                                        }) 
  
  # Get dataframe of final results for tables/plots
  tibble_results <- as_tibble(do.call(rbind, results_survival_prob_diff_final_period)) %>% cbind(loo_covariate)
  names(tibble_results) <- c("survival_prob_difference_point_estimate", "ci_lower_bound", "ci_upper_bound", "loo_covariate")
  
  return(tibble_results)
  
}

# Function to extract results and tabulate from Cox PH models

get_tbl_results_cox_ph_models <- function(model_cox_ph_static_mortality_tube_vs_train_1991,
         model_cox_ph_static_mortality_tube_1991){
  
  # Get tidy table of results from tube vs. train model
  results_tube_vs_train <- tidy(model_cox_ph_static_mortality_tube_vs_train_1991,
                                exponentiate = TRUE,
                                conf.int = TRUE) %>%
    filter(term == "underground1") %>%
    select(term, estimate, conf.low, conf.high) %>%
    mutate(term = "Underground commuter")
  
  results_tube <- tidy(model_cox_ph_static_mortality_tube_1991,
                       exponentiate = TRUE,
                       conf.int = TRUE) %>%
    filter(term == "cumulative_pm25_tfl") %>%
    select(term, estimate, conf.low, conf.high) %>%
    mutate(term = "Cumulative commute PM2.5 exposure")
  
  tbl_results_combined <- bind_rows(results_tube_vs_train,
                                    results_tube)
  
  return(tbl_results_combined)
  
}

# FUnction to generate bootstrap replications of a dataset

get_bootstrap_replications <- function(data,
                                       n_bootstrap_samples){
  
  # Generate bootstrap replications of data using tidymodels::bootstraps
  # including the original data
  boots <- bootstraps(data, times = n_bootstrap_samples, apparent = TRUE)
  
  # Extract ID vector from 'boots' object
  ids <- boots$id
  
  # Generate list of bootstrapped dataframes from 'boots' object
  list_data_bootstrap <- lapply(boots$splits, function(split) analysis(split))
  
  # Name list elements with their bootstrap ID
  names(list_data_bootstrap) <- ids
  
  return(list_data_bootstrap)
  
}