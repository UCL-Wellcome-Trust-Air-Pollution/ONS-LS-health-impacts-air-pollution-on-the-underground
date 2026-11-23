### Name: nonparametric_survival_curve
### Description: Function to estimate non-parametric survival curves for binary  
### exposure/treatment with option to use IP weighting if specified
### Author: CK
### Date created: 18-07-2025
### Date last modified: 21-07-2025

# Comments ---------------------------------------------------------------------

# This function provides identical results to the 'survfit'
# function from the 'survival' package - I checked.

# Function ---------------------------------------------------------------------

# @ param 'data' - dataframe to pass to function
# @ param 'time_var' - variable indicating the time since start of follow up (either calendar time or person time)
# @ param 'event_var' - binary variable (0/1) indicating the occurence of the event by end of follow-up/censoring
# @ param 'exposure_var' - variable indicating the binary exposure variable (0/1)
# @ param 't_start' - numeric indicating first time period
# @ param 't_end' - numeric indicating final time period
# @ param 'weighted' - logical equal to TRUE if want to use IP weights to adjust survival curve (default = FALSE)
# @ param 'ipw_var' - optional variable specifying the IP weights to use (must be specified if weighted = TRUE)
# @ param 'censor_counts_threshold' - threshold below which to censor survival curve data (default is 10)
# @ param 'aggregate_across_years' - logical variable specifying whether to aggregate survival curve across years
# @ param 'n_years_to_aggregate' - number of years to aggregate over (must be specified if 'aggregate_over_years' is TRUE)
# @ return 'tbl_survival' - tibble with 6 columns - time variable, exposure variable, n_events, n_at_risk, hazard_rate, survival_prob

nonparametric_survival_curve <- function(data,
                                         time_var,
                                         event_var,
                                         exposure_var,
                                         t_start,
                                         t_end,
                                         weighted = FALSE,
                                         ipw_var = NULL,
                                         censor_counts_threshold = 10,
                                         aggregate_across_years = FALSE,
                                         n_years_to_aggregate = NULL){
  
  # Checks
  if(weighted == TRUE & missing(ipw_var)) stop("Please either set 'weighted' = FALSE
                                               or specify a variable to use for IP weights")
  
  # Check if 'time_var' is NA and dplyr::filter observations if this is the case - this can happen
  # for cancer outcomes where the individual got cancer before the first census wave
  # We want to start with an event-free population so we remove observations where
  # the event had already occurred by start of follow up
  data <- data %>% dplyr::filter(!is.na({{time_var}}))
  
  # Generate tibble of possible event times and exposure levels
  tbl_t <- tibble(t = t_start:t_end)
  tbl_exposure <- data %>% dplyr::distinct({{exposure_var}})
  tbl_t_exposure_grid <- crossing(tbl_t, tbl_exposure)
  
  # Extract time, event, and exposure vectors to pass to functions below
  time_vec <- pull(data, {{time_var}})
  event_vec <- pull(data, {{event_var}})
  exposure_vec <- pull(data, {{exposure_var}})
  
  # Generate tbl_survival object containing number of individuals at risk, number of events,
  # non-parametric estimate of the hazard rate (n_events / n_at_risk), and non-parametric estimates
  # of the survival function (cumulative product of (1 - hazard rate)) for each exposure level
  # and possible event time t. If weighted == TRUE replace n_events and n_at_risk with sum of
  # weights for the individuals who had an event and individuals at risk respectively
  if(weighted == TRUE){
    
    # Pull weight vector
    ipw_vec <- pull(data, {{ipw_var}})
    
    tbl_survival <- tbl_t_exposure_grid %>% 
      
      rowwise() %>%
      
      dplyr::mutate(
        n_event_unweighted = sum(time_vec == t & event_vec == 1 & exposure_vec == {{exposure_var}}),
        n_event = sum(ipw_vec[time_vec == t & event_vec == 1 & exposure_vec == {{exposure_var}}]),
        n_at_risk = sum(ipw_vec[time_vec >= t & exposure_vec == {{exposure_var}}]),
        hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_) # if n_at_risk == 0 set to NA
      ) %>%
      
      dplyr::ungroup() %>%
      
      dplyr::mutate(
        survival_prob = cumprod(1 - hazard_rate),
        .by = {{exposure_var}}
      ) 
    
    # Aggregate over years if specified
    if(aggregate_across_years == TRUE){
      
      tbl_survival <- tbl_survival %>%
        
        # Reshape time variable 't' to reflect the time groups to be aggregated. The code below generates
        # groups of size 'n_years_to_aggregate', and in the case that there are remainders, these remainders
        # go into the first group
        dplyr::mutate(remainder = n() %% n_years_to_aggregate, 
               group = case_when(row_number() <= remainder ~ 1, 
                                 TRUE ~ ((row_number() - remainder - 1) %/% n_years_to_aggregate) + 1), 
               .by = {{exposure_var}}) %>% 
        dplyr::mutate(t = max(t), .by = group) %>% 
        dplyr::select(-c(remainder, group)) %>%
        
        # Aggregate data to group level. For n_event_unweighted / n_event_weighted, this is just the sum of the total events during the specified time period.
        # For the n_at_risk, it is the n_at_risk in the first of the grouped periods. 
        dplyr::summarise(n_event_unweighted = sum(n_event_unweighted, na.rm = TRUE),
                  n_event = sum(n_event, na.rm = TRUE),
                  n_at_risk = first(n_at_risk),
                  .by = c({{exposure_var}}, t)) %>%
        
        # Recalculate hazard rate and survival probabilities
        dplyr::mutate(hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_)) %>%
        
        dplyr::mutate(
          survival_prob = cumprod(1 - hazard_rate),
          .by = {{exposure_var}}
        ) %>%
        
        # Suppress data where counts are below censoring threshold
        dplyr::mutate(across(c(n_event_unweighted, n_event, n_at_risk, hazard_rate, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
      
    } else if(aggregate_across_years == FALSE){
      
      # Suppress data where counts are below censoring threshold
      tbl_survival <- tbl_survival %>%
        
        # Suppress data where counts are below censoring threshold
        dplyr::mutate(across(c(n_event_unweighted, n_event, n_at_risk, hazard_rate, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .))) 
      
    }
    
  } else if(weighted == FALSE){
    
    tbl_survival <- tbl_t_exposure_grid %>% 
      
      rowwise() %>%
      
      dplyr::mutate(
        n_event_unweighted = sum(time_vec == t & event_vec == 1 & exposure_vec == {{exposure_var}}),
        n_event = sum(time_vec == t & event_vec == 1 & exposure_vec == {{exposure_var}}),
        n_at_risk = sum(time_vec >= t & exposure_vec == {{exposure_var}}),
        hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_) # if n_at_risk == 0 set to NA
      ) %>%
      
      dplyr::ungroup() %>%
      
      dplyr::mutate(
        survival_prob = cumprod(1 - hazard_rate),
        .by = {{exposure_var}}
      ) 
    
    # Aggregate over years if specified
    if(aggregate_across_years == TRUE){
      
      tbl_survival <- tbl_survival %>%
        
        # Reshape time variable 't' to reflect the time groups to be aggregated. The code below generates
        # groups of size 'n_years_to_aggregate', and in the case that there are remainders, these remainders
        # go into the first group
        dplyr::mutate(remainder = n() %% n_years_to_aggregate, 
               group = case_when(row_number() <= remainder ~ 1, 
                                 TRUE ~ ((row_number() - remainder - 1) %/% n_years_to_aggregate) + 1), 
               .by = {{exposure_var}}) %>% 
        dplyr::mutate(t = max(t), .by = group) %>% 
        dplyr::select(-c(remainder, group)) %>%
        
        # Aggregate data to group level. For n_event_unweighted / n_event_weighted, this is just the sum of the total events during the specified time period.
        # For the n_at_risk, it is the n_at_risk in the first of the grouped periods. 
        dplyr::summarise(n_event_unweighted = sum(n_event_unweighted, na.rm = TRUE),
                  n_event = sum(n_event, na.rm = TRUE),
                  n_at_risk = first(n_at_risk),
                  .by = c({{exposure_var}}, t)) %>%
        
        # Recalculate hazard rate and survival probabilities
        dplyr::mutate(hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_)) %>%
        
        dplyr::mutate(
          survival_prob = cumprod(1 - hazard_rate),
          .by = {{exposure_var}}
        ) %>%
        
        # Suppress data where counts are below censoring threshold
        dplyr::mutate(across(c(n_event_unweighted, n_event, n_at_risk, hazard_rate, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .)))
      
    } else if(aggregate_across_years == FALSE){
      
      # Suppress data where counts are below censoring threshold
      tbl_survival <- tbl_survival %>%
        
        # Suppress data where counts are below censoring threshold
        dplyr::mutate(across(c(n_event_unweighted, n_event, n_at_risk, hazard_rate, survival_prob), ~ if_else(n_event_unweighted < censor_counts_threshold, NA_real_, .))) 
      
    }
    
  }
  
  # Get final period survival difference
  tbl_survival <- tbl_survival %>% dplyr::mutate(survival_prob_difference_final_period = {
    final_1 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), !!treated_var == 1), t, n = 1, with_ties = FALSE)$survival_prob
    final_0 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), !!treated_var == 0), t, n = 1, with_ties = FALSE)$survival_prob
    final_1 - final_0
  })
  
  return(tbl_survival)
  
}