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
                                                            dplyr::filter(id == "Apparent") %>%
                                                            dplyr::summarise(survival_prob_difference_final_period = mean(survival_prob_difference_final_period)) %>%
                                                            pull(survival_prob_difference_final_period)
                                                          
                                                          # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
                                                          delta_survival_prob_difference_final_period <- results_bootstrap_survival_curve %>%
                                                            dplyr::filter(id != "Apparent") %>%
                                                            dplyr::summarise(survival_prob_difference_final_period = mean(survival_prob_difference_final_period),
                                                                      .by = id) %>%
                                                            dplyr::mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate) %>%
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
    dplyr::filter(term == "underground") %>%
    dplyr::select(term, estimate, conf.low, conf.high) %>%
    dplyr::mutate(term = "Underground commuter")
  
  results_tube <- tidy(model_cox_ph_static_mortality_tube_1991,
                       exponentiate = TRUE,
                       conf.int = TRUE) %>%
    dplyr::filter(term == "pm25_dose_tfl") %>%
    dplyr::select(term, estimate, conf.low, conf.high) %>%
    dplyr::mutate(term = "Commute inhaled PM2.5 dose")
  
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

# Function to generate one bootstrap dataset
bootstrap_sample <- function(data,
                             id_var) {
  
  stopifnot(is.data.frame(data))
  boot <- bootstraps(data, times = 1)
  analysis(boot$splits[[1]]) %>% dplyr::mutate(!!id_var := row_number())
  
}

# Function to extract point estimate and 95% CI from a dataframe of simulated survival curves using 'nonparametric_survival_curve' function
# from cause-specific analysis

get_survival_prob_point_estimate_conf_int_cause_specific <- function(data,
                                                                     id_var,
                                                                     survival_prob_difference_final_period_var,
                                                                     method,
                                                                     cause){
  
  if(!cause %in% c("Respiratory", "Cardiovascular", "Neurological")) stop("Please set 'cause' to one of 'Respiratory', 'Cardiovascular', or 'Respiratory'")
  
  # Extract point estimate (survival probability difference in final period in the 'Apparent' bootstrap sample)
  survival_prob_difference_point_estimate <- data %>% 
    dplyr::filter({{id_var}} == 0) %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}})) %>%
    pull(survival_prob_difference_final_period)
  
  # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
  delta_survival_prob_difference_final_period <- data %>%
    dplyr::filter({{id_var}} != 0) %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}}),
              .by = id) %>%
    dplyr::mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate) %>%
    arrange(survival_prob_difference_final_period) %>%
    pull(survival_prob_difference_final_period) %>%
    # Remove NAs
    {.[!is.na(.)]}
  
  # Extract lower and upper critical values defined as 2.5th and 97.5th percentiles of the data
  # (add in additional step to account for potential NAs and get 'conservative CIs' i.e. take floor of 2.5th
  # percentile and ceiling of 97.5th percentile)
  lower_idx <- floor(0.025 * length(delta_survival_prob_difference_final_period) + 1)
  upper_idx <- ceiling(0.975 * length(delta_survival_prob_difference_final_period) + 1)
  
  delta_25 <- delta_survival_prob_difference_final_period[lower_idx]
  delta_975 <- delta_survival_prob_difference_final_period[upper_idx] 
  
  # Get upper and lower bounds on the confidence interval for the final period risk difference
  ci_lower_bound <- survival_prob_difference_point_estimate - delta_975
  ci_upper_bound <- survival_prob_difference_point_estimate - delta_25
  
  return(tibble("point_estimate" = survival_prob_difference_point_estimate,
                "ci_lower_bound" = ci_lower_bound,
                "ci_upper_bound" = ci_upper_bound,
                "method" = method,
                "cause" = cause))
  
}

expand_person_time <- function(data, tgrid){
  
  data %>% 
    mutate(
      last_period = pmin(obs_time, max(tgrid)),
      event_in_grid = obs_event == 1L & obs_time <= max(tgrid)
    ) %>% 
    uncount(last_period, .id = "period", .remove = FALSE) %>% 
    mutate(d = factor(
      as.integer(event_in_grid & period == last_period),
      levels = c(0L, 1L)
    ))
  
}

predict_survival <- function(haz_fit, data, tgrid, covariates, a){
  
  # Get vector of time periods
  all_periods <- seq_len(max(tgrid))
  
  # Create grid of ID/time period pairs
  expand_grid(id = data$id, period = all_periods) %>%
    
    # Left join to covariates from main data
    left_join(select(data, id, all_of(covariates)), by = "id") %>%
    
    # Set treatment variable to the desired level
    mutate(A = a) %>% 
    
    # Estimate conditional hazard probability on input data
    mutate(conditional_hazard = pmin(predict(haz_fit, data = .)$predictions[, "1"], 1 - 1e-6)) %>%
    
    # Arrange correctly to aggregate
    arrange(id, period) %>%
    
    # Aggregate conditional survival probabilities by person ID
    mutate(conditional_survival_prob = cumprod(1 - conditional_hazard), 
           .by = id) %>%
    
    # Retain relevant cols
    transmute(id, t = period, !!paste0("conditional_survival_prob_", a) := conditional_survival_prob)
}

# Reshape data into wide format required for lmtp - here create event and censoring
# indicators at each time point for all four outcomes - note that at present censoring only
# occurs when the event takes place, not for any other reason. For e.g. cancer outcomes, we do not
# treat mortality as a censoring event, we instead treat it as a competing event - if you die you
# cannot get cancer (although the reverse is not true). So we add the mortality indicators as competing
# events for cancer outcomes but not the other way round
reshape_for_lmtp <- function(data){
  
  # Get n_periods
  n_periods_mortality <- max(data[["time_at_death_censor"]], na.rm = TRUE)
  n_periods_cancer <- max(data[["time_at_cancer_censor"]], na.rm = TRUE)
  
  data_lmtp <- data %>% 
         
    # Expand grid to person-time
    expand_grid(period = seq_len(n_periods_mortality)) %>%
         
    # Create wide format for mortality, plausible mortality, and implausible mortality and censoring indicators (mortality set to NA in
    # subsequent periods t + k if censored at time t)
    mutate(cens_mortality = case_when(dead_at_censor == 1 ~ as.integer(period <= time_at_death_censor),
                                      dead_at_censor == 0 & time_at_death_censor < max(time_at_death_censor, na.rm = TRUE) ~ as.integer(period < time_at_death_censor),
                                      dead_at_censor == 0 & time_at_death_censor == max(time_at_death_censor, na.rm = TRUE) ~ 1),
           mortality = case_when(
             dead_at_censor == 1 ~ as.numeric(period >= time_at_death_censor),
             period <= time_at_death_censor ~ 0,
             TRUE ~ NA_real_
             ),
           plausible_mortality = case_when(
             plausible_dead_at_censor == 1 ~ as.numeric(period >= time_at_death_censor),
             period <= time_at_death_censor ~ 0,
             TRUE ~ NA_real_
           ),
           implausible_mortality = case_when(
             implausible_dead_at_censor == 1 ~ as.numeric(period >= time_at_death_censor),
             period <= time_at_death_censor ~ 0,
             TRUE ~ NA_real_
           )
           ) %>%
    pivot_wider(
      names_from = period,
      values_from = c(mortality, plausible_mortality, implausible_mortality, cens_mortality),
      names_sep = "_"
      ) %>%
    
    # Create cancer, plausible cancer variables and associated censoring indicators
    expand_grid(period = seq_len(n_periods_cancer)) %>%
    
    mutate(cens_cancer = case_when(cancer_at_censor == 1 ~ as.integer(period <= time_at_cancer_censor),
                                   dead_at_censor == 1 & time_at_cancer_censor == time_at_death_censor ~ as.integer(period <= time_at_cancer_censor),
                                   cancer_at_censor == 0 & time_at_cancer_censor < max(time_at_cancer_censor, na.rm = TRUE) ~ as.integer(period < time_at_cancer_censor),
                                   cancer_at_censor == 0 & time_at_cancer_censor == max(time_at_cancer_censor, na.rm = TRUE) ~ 1),
           cens_plausible_cancer = case_when(plausible_cancer_at_censor == 1 ~ as.integer(period <= time_at_plausible_cancer_censor),
                                             dead_at_censor == 1 & time_at_plausible_cancer_censor == time_at_death_censor ~ as.integer(period <= time_at_plausible_cancer_censor),
                                             plausible_cancer_at_censor == 0 & time_at_plausible_cancer_censor < max(time_at_plausible_cancer_censor, na.rm = TRUE) ~ as.integer(period < time_at_plausible_cancer_censor),
                                             plausible_cancer_at_censor == 0 & time_at_plausible_cancer_censor == max(time_at_plausible_cancer_censor, na.rm = TRUE) ~ 1),
           cancer = case_when(
             cancer_at_censor == 1 ~ as.numeric(period >= time_at_cancer_censor),
             period <= time_at_cancer_censor ~ 0,
             TRUE ~ NA_real_
           ),
           plausible_cancer = case_when(
             plausible_cancer_at_censor == 1 ~ as.numeric(period >= time_at_plausible_cancer_censor),
             period <= time_at_plausible_cancer_censor ~ 0,
             TRUE ~ NA_real_
           )
    ) %>%
    pivot_wider(
      names_from = period,
      values_from = c(cancer, plausible_cancer, cens_cancer, cens_plausible_cancer),
      names_sep = "_"
    )
  
  return(data_lmtp)
  
}

reshape_decadal <- function(data){
  
  data <- data %>%
    
    # Rename and duplicate Census wave columns to annual frequency
    dplyr::rename_with(~ stringr::str_replace_all(.x, c(
      "_1991$" = "_1",
      "_2001$" = "_11",
      "_2011$" = "_21"
    ))) 
  
      stems <- stringr::str_remove(stringr::str_subset(names(data), "_1$"), "_1$")
      
      spec <- tidyr::expand_grid(stem = stems, period = setdiff(1:31, c(1, 11, 21))) %>%
        
        dplyr::mutate(
          base = dplyr::case_when(period <= 10 ~ 1L, period <= 20 ~ 11L, TRUE ~ 21L),
          new = paste0(stem, "_", period),
          src = paste0(stem, "_", base)
        )
      
      ordered_cols <- tidyr::expand_grid(stem = stems, period = 1:31) %>%
            dplyr::transmute(col = paste0(stem, "_", period)) %>%
            dplyr::pull(col)
      
      data %>%
        dplyr::mutate(!!!rlang::set_names(rlang::syms(spec$src), spec$new)) %>%
        dplyr::relocate(dplyr::all_of(ordered_cols))
  
}

get_results_survival_curve_lmtp_loo <- function(data,
                                                trt,
                                                outcomes,
                                                baseline = NULL,
                                                time_vary = NULL,
                                                cens = NULL,
                                                compete = NULL,
                                                list_shift = NULL,
                                                estimator,
                                                k = Inf,
                                                learners_outcome,
                                                learners_trt,
                                                folds = 10,
                                                censor_counts_threshold = 10){
  
  results <- lapply(baseline,function(v){
    covars <- setdiff(baseline, v)
    res <- get_survival_curve_lmtp(data,
                            trt,
                            outcomes,
                            baseline = covars,
                            time_vary,
                            cens,
                            compete,
                            list_shift,
                            estimator,
                            k,
                            learners_outcome,
                            learners_trt,
                            folds,
                            censor_counts_threshold)
    output <- list(res, "loo_covariate" = v)
  })
  
}

combine_objects <- function(objs, label_name = "loo_covariate"){
  
  tagged <- purrr::map(objs, function(x){
    loo_covariate <- x[[2]]
    map(x[[1]], ~ dplyr::mutate(.x, !!label_name := loo_covariate))
  })
  
  list(
    df1 = dplyr::bind_rows(purrr::map(tagged, 1)),
    df2 = dplyr::bind_rows(purrr::map(tagged, 2))
  )
}

# Patchwork utility functions

stack_panel <- function(top, bottom, heights = c(1,1)){
  top / bottom + plot_layout(heights = heights)
}

grid_panels <- function(..., ncol = 2, tag_levels = list(c("a", "c", "b", "d", "e", "g", "f", "h")), title = NULL, legend_position = "bottom"){
  wrap_plots(list(...), ncol = ncol) + 
    plot_layout(guides = "collect") + 
    plot_annotation(title = title, tag_levels = tag_levels) &
    theme(legend.position = legend_position,
          plot.margin = margin(2, 5.5, 2, 5.5))
}

make_conditional_shift <- function(data, trt, covs, delta = 0.5, tau = 0.05, feasible = TRUE){
  
  qmods <- lapply(trt, function(a){
    v <- covs[[a]]
    v <- v[vapply(data[v], function(x) length(unique(x[!is.na(x)])) > 1, logical(1))]
    lm(reformulate(v, response = a), tau = tau, data = data)
  })
  names(qmods) <- trt
  
  function(data, trt){
    a_t <- data[[trt]]
    q_lo <- predict(qmods[[trt]], newdata = data) + quantile(residuals(qmods[[trt]]), tau, na.rm = T)
    shifted <- delta * a_t
    if(feasible){
      ifelse(shifted >= q_lo, shifted, a_t)
    } else{
    pmax(shifted, q_lo)
    }
  }
}