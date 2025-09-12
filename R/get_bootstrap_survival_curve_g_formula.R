### Name: get_bootstrap_survival_curve_g_formula
### Description: Function to estimate survival curve using g-formula methods (
### expansion of dataset, outcome modelling, prediction, standardisation to the 
### empirical distribution of the confounders)
### Author: CK
### Date created: 05-08-2025
### Date last modified: 05-08-2025

# Comments ---------------------------------------------------------------------

# Currently, assume that conditional hazards model is a generalised linear model
# with baseline hazard given by a natural spline function of time. User can specify the
# variable `linear_interactions` which gives a set of predictors to be included
# in linear interactions with the natural spline function of time, and `linear_predictors`
# to specify the baseline set of linear predictors to be included. FUnction in its
# current guise only works with glmnet since we use a penalty.factor argument - this
# could be fixed later

# Function ---------------------------------------------------------------------

# @ param 'data' - dataframe to pass to function
# @ param ' n_bootstrap_samples' - number of bootstrap samples to simulate
# @ param 'time_var' - time to event/censor variable
# @ param 'event_var' - event indicator column
# @ param 'treated_var' - binary treatment variable
# @ param 'linear_predictors' - character vector of linear predictors to include in hazards model (note: should include 'treated_var')
# @ param 't_start' - numeric indicating first time period
# @ param 't_end' - numeric indicating final time period
# @ param 'censor_counts_threshold' - threshold below which to censor survival curve data (default is 10)
# @ param 'aggregate_across_years' - logical variable specifying whether to aggregate survival curve across years
# @ param 'n_years_to_aggregate' - number of years to aggregate over (must be specified if 'aggregate_over_years' is TRUE)
# @ return `results` - dataframe of estimated survival curves across main data + each bootstrap replication

get_bootstrap_survival_curve_g_formula <- function(list_data_bootstrap,
                                         time_var,
                                         event_var,
                                         treated_var,
                                         linear_predictors,
                                         t_start,
                                         t_end,
                                         censor_counts_threshold = 10,
                                         aggregate_across_years = FALSE,
                                         n_years_to_aggregate = NULL,
                                         ...){
  
  # Use rlang to ensym character variables passed to function, to use in non-standard
  #evaluation
  time_var <- ensym(time_var)
  event_var <- ensym(event_var)
  treated_var <- ensym(treated_var)

  # Calculate number of time periods (use to expand dataset later on)
  n_periods <- t_end - t_start + 1
  
  # Generate results from bootstrap samples
  results <- future_map(list_data_bootstrap, .options = furrr_options(seed = TRUE),
                        
                        function(data){
                          
                          # Subset data to remove rows where the 'time_var' is equal to zero - this can happen
                          # when individuals had cancer prior to start of follow up (1991)
                          data <- filter(data, !is.na({{time_var}}))
                          
                          # Generate new unique ID column (necessary for bootstrap samples)
                          data <- data %>% mutate(id = row_number())
  
                          # Expand dataset to person-time format with (t_end - t_start + 1) rows
  data_person_time <- do.call("rbind", replicate(n_periods, data, simplify = FALSE)) %>%
    
    arrange(id) %>%
    
    # Create new time variable (starting with t = 0)
    mutate(t = row_number() - 1,
           .by = id) %>%
    
    # Create 'event_id' variable equal to 1 if the event time is <= t
    mutate(event_id = if_else(!!time_var <= t & !!event_var == 1, 1, 0)) %>%
    
    # Mutate 'event_id' variable so that final row with non-NA outcome data is either
    # the administrative censoring date or the first date of the event (but this means
    # that the rows are retained to formulate predictions in the steps below)
    mutate(time_since_event = cumsum(event_id),
           .by = id) %>%
    
    mutate(event_id = if_else(time_since_event <= 1, event_id, NA_real_)) %>%
    
    select(-time_since_event) %>%
    
    # set event_id to factor with levels "yes" / "no" to avoid make.names error
    mutate(event_id = factor(event_id)) %>%
    mutate(event_id := fct_recode(event_id, "yes" = "1", "no" = "0"))
  
  # Create two copies of the person-time dataset for prediction - one with all treatment
  # values set to 1, the other with treatment set to 0
  data_person_time_all_treated <- mutate(data_person_time, "{{treated_var}}" := factor(1))
  data_person_time_all_untreated <- mutate(data_person_time, "{{treated_var}}" := factor(0))
  
  # Estimate model for the conditional hazards
  
  # Generate formula to pass to model - add time FE
  fmla <- formula(paste("event_id ~ factor(t) + ",
                        paste0(linear_predictors, collapse = " + ")))
  
  # Train model using glm function (quicker than using caret with cross-validation)
  mod <- glm(fmla, data = data_person_time, family = "binomial")

  # Generate predicted conditional hazards on synthetic datasets
  conditional_hazard_all_treated <- predict(mod, data_person_time_all_treated, type = "response")
  conditional_hazard_all_untreated <- predict(mod, data_person_time_all_untreated, type = "response")
  

  # Merge estimated conditional hazards to the original data and generate cumulative
  # survival probabilities for each individual (defined as cumulative product of 1 minus the conditional hazard)
  data_person_time <- cbind(data_person_time,
                            conditional_hazard_all_treated,
                            conditional_hazard_all_untreated) %>%

    arrange(id, t) %>%

    mutate(conditional_survival_prob_treated = cumprod(1 - conditional_hazard_all_treated),
           conditional_survival_prob_untreated = cumprod(1 - conditional_hazard_all_untreated),
           .by = id)

  # Standardise conditional survival probabilities to empirical distribution of the confounders
  # by averaging across individuals for each time t, and get unweighted counts of events
  # to feed into primary suppression
  tbl_survival <- data_person_time %>%

    summarise(n_event_unweighted_treated = sum(!!time_var == t & !!event_var == 1 & !!treated_var == 1),
              n_event_unweighted_untreated = sum(!!time_var == t & !!event_var == 1 & !!treated_var == 0),
              survival_prob_treated = mean(conditional_survival_prob_treated),
              survival_prob_untreated = mean(conditional_survival_prob_untreated),
              .by = t) %>%

    pivot_longer(-t, 
                 names_pattern = "(.*)_(treated|untreated)",
                 names_to = c(".value", as_string(ensym(treated_var)))) %>%

    mutate("{{treated_var}}" := factor(if_else(!!treated_var == "treated", 1, 0)))
  
  # If aggregating marginal survival probabilities across multiple years, do so here
  # Because the yearly marginal survival probabilities are already based on the cumulative
  # individual-level conditional survival probabilities, we only need to take the last
  # value of the marginal survival probability in the time groups defined by the 'n_years_to_aggregate' 
  # variable
  if(aggregate_across_years == TRUE){
    
    tbl_survival <- tbl_survival %>%
      
      # Generate time group variable grouping together years in clusters of size 'n_years_to_aggregate' 
      # Generate indicator variable for period over which to aggregate
      mutate(t = t %/% n_years_to_aggregate * n_years_to_aggregate) %>%
      
      # Generate marginal survival probabilities in treated/untreated group and count
      # unweighted number of events by year group
      summarise(n_event_unweighted = sum(n_event_unweighted, na.rm = TRUE),
                survival_prob = last(survival_prob),
                .by = c(!!treated_var, t)) %>%
      
      # Suppress data where counts are below censoring threshold
      mutate(across(c(n_event_unweighted, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
    
  } else if(aggregate_across_years == FALSE){
    
    tbl_survival <- tbl_survival %>%
      
      # Suppress data where counts are below censoring threshold
      mutate(across(c(n_event_unweighted, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
      
  }

  return(tbl_survival)
  
                        })
  
  # Join IDs to output dataframes and unlist into single dataframe
  results <- imap(results, ~ .x %>% mutate(id = .y)) %>% bind_rows()

  # Generate new column capturing the final period risk difference (arrange by time, treatment variable, and bootstrap replication
  # so only need to take the last value for survival_prob and subtract the second-last)
  results <- results %>%

    arrange(id, t, {{treated_var}}) %>%

    mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
           .by = id)
  
}