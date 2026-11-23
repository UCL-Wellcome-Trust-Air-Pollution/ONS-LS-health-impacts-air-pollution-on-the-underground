### Name: get_bootstrap_survival_curve_continuous_exposure_g_formula
### Description: Function to estimate survival curve using g-formula methods (
### expansion of dataset, outcome modelling, prediction, standardisation to the 
### empirical distribution of the confounders) with a continuous treatment (cumulative
### TfL PM2.5 exposure)
### Author: CK
### Date created: 05-08-2025
### Date last modified: 05-08-2025

# Comments ---------------------------------------------------------------------

# Based largely on `get_survival_curve_g_formula` function. The difference is that
# ths function admits a continuous treatment, and generates counterfactual survival
# curves based on a hypothetical intervention where the continuous treatment is changed
# by a scaling factor (to represent a proportional shift in exposure)

# Function ---------------------------------------------------------------------

# @ param 'data' - dataframe to pass to function
# @ param ' n_bootstrap_samples' - number of bootstrap samples to use
# @ param 'time_var' - time to event/censor variable
# @ param 'event_var' - event indicator column
# @ param 'treated_var' - binary treatment variable
# @ param 'linear_predictors' - character vector of linear predictors to include in hazards model (note: should include 'treated_var')
# @ param 't_start' - numeric indicating first time period
# @ param 't_end' - numeric indicating final time period
# @ param 'parallelise' - logical statement specifying whether to parallelise the caret::train call (useful for computationally intensive models)
# @ param 'exposure_scaling_factor' - numeric variable representing scaling factor for counterfactual exposure (values < 1 indicate reduction)
# @ param 'censor_counts_threshold' - threshold below which to censor survival curve data (default is 10)
# @ param 'aggregate_across_years' - logical variable specifying whether to aggregate survival curve across years
# @ param 'n_years_to_aggregate' - number of years to aggregate over (must be specified if 'aggregate_over_years' is TRUE)
# @ return `results` - dataframe of estimated survival curves across main data + each bootstrap replication

get_bootstrap_survival_curve_continuous_exposure_g_formula <- function(data,
                                         time_var,
                                         event_var,
                                         treated_var,
                                         linear_predictors,
                                         t_start,
                                         t_end,
                                         parallelise = FALSE,
                                         exposure_scaling_factor,
                                         censor_counts_threshold = 10,
                                         aggregate_across_years = FALSE,
                                         n_years_to_aggregate = NULL,
                                         ...){
  
  # Use rlang to ensym character variables passed to function, to use in non-standard
  #evaluation
  time_var <- ensym(time_var)
  event_var <- ensym(event_var)
  treated_var <- ensym(treated_var)
  
  # Expand dataset to person-time format with (t_end - t_start + 1) rows
  n_periods <- t_end - t_start + 1
                            
                            # Subset data to remove rows where the 'time_var' is equal to zero - this can happen
                            # when individuals had cancer prior to start of follow up (1991)
                            data <- dplyr::filter(data, !is.na({{time_var}})) %>%
                              
                              dplyr::select({{time_var}}, {{event_var}}, {{treated_var}}, linear_predictors) 
                            
                            # Generate new unique ID column (necessary for bootstrap samples)
                            data <- data %>% dplyr::mutate(id = row_number())
                            
                            data_person_time <- do.call("rbind", replicate(n_periods, data, simplify = FALSE)) %>%
                              
                              arrange(id) %>%
                              
                              # Create new time variable (starting with t = 0)
                              dplyr::mutate(t = row_number() - 1,
                                     .by = id) %>%
                              
                              # Create 'event_id' variable equal to 1 if the event time is <= t
                              dplyr::mutate(event_id = if_else(!!time_var <= t & !!event_var == 1, 1, 0)) %>%
                              
                              # dplyr::mutate 'event_id' variable so that final row with non-NA outcome data is either
                              # the administrative censoring date or the first date of the event (but this means
                              # that the rows are retained to formulate predictions in the steps below)
                              dplyr::mutate(time_since_event = cumsum(event_id),
                                     .by = id) %>%
                              
                              dplyr::mutate(event_id = if_else(time_since_event <= 1, event_id, NA_real_)) %>%
                              
                              dplyr::select(-time_since_event) %>%
                              
                              # set event_id to factor with levels "yes" / "no" to avoid make.names error
                              dplyr::mutate(event_id = factor(event_id)) %>%
                              dplyr::mutate(event_id := fct_recode(event_id, "yes" = "1", "no" = "0")) 
                            
                            # Create copy of the person-time dataset for prediction with treatment variable scaled by scaling factor
                            data_person_time_scaled_treatment <- dplyr::mutate(data_person_time, "{{treated_var}}" := exposure_scaling_factor * !!treated_var)
                            
                            # Estimate model for the conditional hazards
                            
                            # Generate formula to pass to model - including time fixed effects
                            fmla <- formula(paste("event_id ~ factor(t) + ",
                                                  as_string(treated_var),
                                                  " + ",
                                                  paste0(linear_predictors, collapse = " + ")))
                            
                            # Train model on the training data 
                            mod <- glm(fmla, data = data_person_time, family = binomial())
                            
                            # Generate predicted conditional hazards on synthetic dataset and original data
                            conditional_hazard_true <- predict(mod, data_person_time, type = "response")
                            conditional_hazard_counterfactual <- predict(mod, data_person_time_scaled_treatment, type = "response")
                            
                            # Merge estimated conditional hazards to the original data and generate cumulative
                            # survival probabilities for each individual (defined as cumulative product of 1 minus the conditional hazard)
                            data_person_time <- cbind(data_person_time,
                                                      conditional_hazard_true,
                                                      conditional_hazard_counterfactual) %>%
                              
                              arrange(id, t) %>%
                              
                              dplyr::mutate(conditional_survival_prob_true = cumprod(1 - conditional_hazard_true),
                                     conditional_survival_prob_counterfactual = cumprod(1 - conditional_hazard_counterfactual),
                                     .by = id)
                            
                            # Standardise conditional survival probabilities to empirical distribution of the confounders
                            # by averaging across individuals for each time t (bit hacky but reset suffix on survival prob variable
                            # to 'treated' and 'untreated' to faciliate easy pivot_longer and then change back to 'True' and 'Counterfactual')
                            tbl_survival <- data_person_time %>%
                              
                              dplyr::summarise(n_event_unweighted = sum(!!time_var == t & !!event_var == 1),
                                        survival_prob_treated = mean(conditional_survival_prob_true),
                                        survival_prob_untreated = mean(conditional_survival_prob_counterfactual),
                                        .by = t) %>%
                              
                              pivot_longer(-c(t, n_event_unweighted), 
                                           names_pattern = "(.*)_(treated|untreated)",
                                           names_to = c(".value", as_string(ensym(treated_var)))) %>%
                              
                              dplyr::mutate("{{treated_var}}" := factor(if_else(!!treated_var == "treated", "True", "Counterfactual")))
                            
                            # If aggregating marginal survival probabilities across multiple years, do so here
                            # Because the yearly marginal survival probabilities are already based on the cumulative
                            # individual-level conditional survival probabilities, we only need to take the last
                            # value of the marginal survival probability in the time groups defined by the 'n_years_to_aggregate' 
                            # variable
                            if(aggregate_across_years == TRUE){
                              
                              tbl_survival <- tbl_survival %>%
                                
                                # Reshape time variable 't' to reflect the time groups to be aggregated. The code below generates
                                # groups of size 'n_years_to_aggregate', and in the case that there are remainders, these remainders
                                # go into the first group
                                dplyr::mutate(remainder = n() %% n_years_to_aggregate, 
                                       group = case_when(row_number() <= remainder ~ 1, 
                                                         TRUE ~ ((row_number() - remainder - 1) %/% n_years_to_aggregate) + 1), 
                                       .by = !!treated_var) %>% 
                                dplyr::mutate(t = max(t), .by = group) %>% 
                                dplyr::select(-c(remainder, group)) %>%
                                
                                # Generate marginal survival probabilities in treated/untreated group and count
                                # unweighted number of events by year group
                                dplyr::summarise(n_event_unweighted = sum(n_event_unweighted, na.rm = TRUE),
                                          survival_prob = last(survival_prob),
                                          .by = c(!!treated_var, t)) %>%
                                
                                # Suppress data where counts are below censoring threshold
                                dplyr::mutate(across(c(n_event_unweighted, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
                              
                            } else if(aggregate_across_years == FALSE){
                              
                              tbl_survival <- tbl_survival %>%
                                
                                # Suppress data where counts are below censoring threshold
                                dplyr::mutate(across(c(n_event_unweighted, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
                              
                            }
                            
                            # Get final period survival difference
                            tbl_survival <- tbl_survival %>% dplyr::mutate(survival_prob_difference_final_period = {
                              final_1 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), {{exposure_var}} == 1), t, n = 1, with_ties = FALSE)$survival_prob
                              final_0 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), {{exposure_var}} == 0), t, n = 1, with_ties = FALSE)$survival_prob
                              final_1 - final_0
                            })
                            
                            return(tbl_survival)
  
}