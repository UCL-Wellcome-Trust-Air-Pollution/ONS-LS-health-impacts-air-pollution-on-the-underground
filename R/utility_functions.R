### Name: utility_functions
### Description: List of utility functions
### Author: CK
### Date created: 04-08-2025
### Date last modified: 04-08-2025

# Comments ---------------------------------------------------------------------

# Utility functions for general use in the analysis pipeline

# Functions --------------------------------------------------------------------

# Function to censor cells in gtsummary table based on cutoff to avoid statistical disclosure
censor_n <- function(x, cutoff = 10){
  
  n <- as.numeric(str_extract(x, "^[^ ]+"))
  
  ifelse(!is.na(n) & n < cutoff, "-", x)
  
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
    dplyr::filter(term == "cumulative_pm25_tfl") %>%
    dplyr::select(term, estimate, conf.low, conf.high) %>%
    dplyr::mutate(term = "Cumulative commute PM2.5 exposure")
  
  tbl_results_combined <- bind_rows(results_tube_vs_train,
                                    results_tube)
  
  return(tbl_results_combined)
  
}

# Function to generate one bootstrap dataset
bootstrap_sample <- function(data,
                             id_var) {
  
  stopifnot(is.data.frame(data))
  boot <- bootstraps(data, times = 1)
  analysis(boot$splits[[1]]) %>% dplyr::mutate(!!id_var := row_number())
  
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
                                   cancer_at_censor == 0 & time_at_cancer_censor < max(time_at_cancer_censor, na.rm = TRUE) ~ as.integer(period < time_at_cancer_censor),
                                   cancer_at_censor == 0 & time_at_cancer_censor == max(time_at_cancer_censor, na.rm = TRUE) ~ 1),
           cens_plausible_cancer = case_when(plausible_cancer_at_censor == 1 ~ as.integer(period <= time_at_plausible_cancer_censor),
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

grid_panels <- function(..., ncol = 2, tag_levels = "a", title = NULL, legend_position = "bottom"){
  wrap_plots(list(...), ncol = ncol) + 
    plot_layout(guides = "collect") + 
    plot_annotation(title = title, tag_levels = tag_levels) &
    theme(legend.position = legend_position)
}

