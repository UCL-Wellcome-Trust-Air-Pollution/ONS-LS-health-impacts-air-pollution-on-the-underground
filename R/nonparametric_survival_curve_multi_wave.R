### Name: nonparametric_survival_curve_multi_wave_ipw
### Description: Function to estimate non-parametric survival curves for binary  
### exposure/treatment for multiple Census waves with option to use dynamic IP weighting
### Author: CK
### Date created: 18-08-2025
### Date last modified: 18-08-2025

# Comments ---------------------------------------------------------------------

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

nonparametric_survival_curve_multi_wave <- function(data,
                                                    id_var,
                                                    time_var,
                                                    event_var,
                                                    exposure_var,
                                                    t_start,
                                                    t_end,
                                                    weighted = FALSE,
                                                    ipw_var,
                                                    censor_counts_threshold = 10,
                                                    aggregate_across_years = FALSE,
                                                    n_years_to_aggregate = NULL){
  
  # Subset data
  data <- dplyr::select(data, {{time_var}}, {{event_var}}, {{id_var}}, starts_with(as_string(ensym(exposure_var))), starts_with(as_string(ensym(ipw_var))))
  
  # Create symbols for `exposure_var` at each Census wave
  exposure_var_1991 <- sym(paste0(as_string(ensym(exposure_var)), "_1991"))
  exposure_var_2001 <- sym(paste0(as_string(ensym(exposure_var)), "_2001"))
  exposure_var_2011 <- sym(paste0(as_string(ensym(exposure_var)), "_2011"))
  
  # Create symbols for `ipw_var` at each Census wave
  ipw_1991 <- sym(paste0(as_string(ensym(ipw_var)), "_1991"))
  ipw_2001 <- sym(paste0(as_string(ensym(ipw_var)), "_2001"))
  ipw_2011 <- sym(paste0(as_string(ensym(ipw_var)), "_2011"))
  
  # Generate 'long format' data with one copy of each row for each possible event time, 
  # and merge time-dependent IPW into one column (`ipw`)
  n_periods <- t_end - t_start + 1
  
  data_long <- do.call("rbind", replicate(n_periods, data, simplify = FALSE)) %>%
    
    arrange({{id_var}}) %>%
    
    # Create new time variable (starting with t = 0)
    dplyr::mutate(t = row_number() - 1,
           .by = {{id_var}}) %>%
    
    # Generate merged exposure variable column. 
    dplyr::mutate("{{exposure_var}}" := case_when(
      is.na(!!exposure_var_2001) ~ !!exposure_var_1991,
      is.na(!!exposure_var_2011) & !is.na(!!exposure_var_2001) & t <= 9 ~ !!exposure_var_1991,
      is.na(!!exposure_var_2011) & !is.na(!!exposure_var_2001) & t > 9 ~ !!exposure_var_2001,
      !is.na(!!exposure_var_2011) & !is.na(!!exposure_var_2001) & t <= 9 ~ !!exposure_var_1991,
      !is.na(!!exposure_var_2011) & !is.na(!!exposure_var_2001) & between(t, 9, 19) ~ !!exposure_var_2001,
      !is.na(!!exposure_var_2011) & !is.na(!!exposure_var_2001) & t > 19 ~ !!exposure_var_2011,
      )) %>%
    
    # Generate merged IP weight column. If missing 2001 IPW, use 1991 IPW for all periods.
    # If missing 2011 IPW, use 1991 IPW up to 2001 (t = 9) and then use 1991 * 2001 IPW. If all IPW
    # available, use 1991 IPW up to 2000, 1991 * 2001 IPW up to 2010, and 1991 * 2001 * 2011 IPW until end of follow up
    dplyr::mutate(ipw = case_when(is.na(!!ipw_2001) ~ !!ipw_1991,
                           is.na(!!ipw_2011) & !is.na(!!ipw_2001) & t <= 9 ~ !!ipw_1991,
                           is.na(!!ipw_2011) & !is.na(!!ipw_2001) & t > 9 ~ !!ipw_1991 * !!ipw_2001,
                           !is.na(!!ipw_2011) & !is.na(!!ipw_2001) & t <= 9 ~ !!ipw_1991,
                           !is.na(!!ipw_2011) & !is.na(!!ipw_2001) & between(t, 9, 19) ~ !!ipw_1991 * !!ipw_2001,
                           !is.na(!!ipw_2011) & !is.na(!!ipw_2001) & t > 19 ~ !!ipw_1991 * !!ipw_2001 * !!ipw_2011,
    )) %>%
    
    # Exclude observations who 'deviate' from their assigned treatment at some point during the follow-up period.
    # This can occur if individuals transition from taking the tube to the train, or vice versa. We can test this
    # by taking the sum of the binary treatment variable and checking if it is different to n_periods or 0
    dplyr::mutate(change_treatment = if_else(sum({{exposure_var}} == 1) %in% c(0, n_periods), 0, 1),
           .by = {{id_var}}) %>%
    
    dplyr::filter(change_treatment == 0) 
  
  # Generate non-parametric survival curve - if `weighted` == TRUE then use IP weights to generate ratio of n_event to n_at_risk
  # for each possible exposure level and event time t
  
  if(weighted == TRUE){
    
  tbl_survival <- data_long %>%
    
    dplyr::summarise(n_event_unweighted = sum({{time_var}} == t & {{event_var}} == 1, na.rm = TRUE),
              n_event = sum(ipw[{{time_var}} == t & {{event_var}} == 1], na.rm = TRUE),
              n_at_risk = sum(ipw[{{time_var}} >= t], na.rm = TRUE),
              hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_),
              .by = c({{exposure_var}}, t)) %>%
    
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
    
    tbl_survival <- data_long %>%
      
      dplyr::summarise(n_event_unweighted = sum({{time_var}} == t & {{event_var}} == 1, na.rm = TRUE),
                n_event = sum({{time_var}} == t & {{event_var}} == 1, na.rm = TRUE),
                n_at_risk = sum({{time_var}} >= t, na.rm = TRUE),
                hazard_rate = if_else(n_at_risk > 0, n_event / n_at_risk, NA_real_),
                .by = c({{exposure_var}}, t)) %>%
      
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
    final_1 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), {{exposure_var}} == 1), t, n = 1, with_ties = FALSE)$survival_prob
    final_0 <- dplyr::slice_max(dplyr::filter(dplyr::pick(dplyr::everything()), {{exposure_var}} == 0), t, n = 1, with_ties = FALSE)$survival_prob
    final_1 - final_0
  })
  
  return(tbl_survival)
  
}