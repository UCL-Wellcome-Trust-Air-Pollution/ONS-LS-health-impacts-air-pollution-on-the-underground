### Name: fit_cox_model
### Description: Script to fit a Cox model given an arbitrary dataset, list of covariates,
### strata, and time/event variables. There is also functionality to run a model with time-varying
### covariates (i.e. with time intervals) using the model_type = 'time_varying' option
### Author: CK
### Date created: 30-05-2025
### Date last modified: 30-05-2025

# Comments ---------------------------------------------------------------------

# All arguments must be quoted except `data`

# Function ---------------------------------------------------------------------

# @ param `data` - dataframe to pass to model
# @ param `event_var` - event indicator
# @ param `time_var` - time variable
# @ param `interval_start_var` - variable for interval start time (only relevant for time-varying Cox model)
# @ param `interval_end_var` - variable for interval end time (only relevant for time-varying Cox model)
# @ param `exposure_vars` - exposure variables of interest
# @ param `covariates` - vector of covariates to include for adjustment
# @ param `strata` - vector of stratifying variables
# @ param `type` - Cox model type (must be 'right' or 'interval')
# @ return `fit` - fitted Cox model

fit_cox_model <- function(data,
                          event_var,
                          time_var = NULL,
                          interval_start_var = NULL,
                          interval_end_var = NULL,
                          exposure_vars,
                          covariates = NULL,
                          strata = NULL,
                          type,
                          ...){
  
  # Initial checks - check that 'type' correctly specified, time variables correctly described
  # and exposure variables specified
  if(!type %in% c("right", "interval")) stop("Please select type = 'right' or 'interval'. 
                                             For a static Cox model without time-varying covariates
                                             select 'right' (for right censoring). For an interval-based
                                             model with time-varying covariates select 'interval'.")
  
  if(type == "right" & (is.null(time_var))) 
  stop("If type = 'right' please select a value for time_var, which should be the variable indicating follow-up time.")
  
  if(type == "interval" & (is.null(interval_start_var) | is.null(interval_end_var))) 
  stop("If type = 'interval' please select values for interval_start_var and interval_end_var, 
  which should be the variable indicating the time intervals over which the covariates are allowed to vary.")
  
  if(missing(exposure_vars)) stop("Please specify at least one exposure variable")
  if(is.null(exposure_vars)) stop("Please specify at least one exposure variable")
  
  # Get character string for covariates & stratifying variables if any specified
  covariates_string <- ifelse(is.null(covariates), "", paste0(" + ", paste0(covariates, collapse = " + ")))
  strata_string <- ifelse(is.null(strata), "", paste0(" + strata(", paste0(strata, collapse = ", "), ")"))
  
  # Set up model formula based on model type
  if(type == "right") formula_string <- paste0("Surv(", time_var, ", ", event_var, ") ~ ", 
                                               paste0(exposure_vars, collapse = " + "),
                                               covariates_string,
                                               strata_string)
  
  if(type == "interval") formula_string <- paste0("Surv(", interval_start_var, ", ", 
                                                  interval_end_var, ", ", 
                                                  event_var, ") ~ ", 
                                                  paste0(exposure_vars, collapse = " + "),
                                                  covariates_string,
                                                  strata_string)
  
  # Fit Cox PH model
  fit <- coxph(as.formula(formula_string), data = data, ...)
  
  return(fit)
  
}
