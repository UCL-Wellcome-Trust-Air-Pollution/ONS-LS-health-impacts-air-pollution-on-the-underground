### Script name: _targets.R
### Author: CK
### Last edit: 27-05-2025

# Description ------------------------------------------------------------------

# Main targets script to define analysis pipeline for ONS-LS tube study
# Different sections of the analysis are stored under different headings
# NOTE: WE HAVE REMOVED FILE PATHS TO OBJECTS WITHIN THE SRS IN THE 'LOAD AND CLEAN DATA' SECTION

################################################################################
### SETUP ######################################################################
################################################################################

# Load necessary packages to run pipeline -------------------------------------

source("")

load_packages(install_location = "*",
              repo_location = "*",
              package_list = c("here", "xfun", "janitor", "dplyr", "tibble", "ggplot2", 
                               "ggpubr", "ggExtra", "stargazer","targets", "usethis",
                               "stringr", "labelled", "gt", "gtsummary", "rlang",
                               "viridis", "survival", "survminer", "visNetwork",
                               "haven", "caret", "class", "rpart", "ranger", "tidylog",
                               "conflicted", "doParallel", "patchwork", "boot", "glmnet", "cobalt",
                               "forcats", "tidyr", "car", "tidymodels", "broom.helpers"))

library(here)
library(targets)
library(haven)
library(dplyr)
library(ggplot2)
library(furrr)

# Set options
tar_option_set(packages = c("here", "xfun", "janitor", "dplyr", "tibble", "ggplot2", 
                            "ggpubr", "ggExtra", "stargazer","targets", "usethis",
                            "stringr", "labelled", "gt", "gtsummary", "rlang",
                            "viridis", "survival", "survminer", "visNetwork",
                            "haven", "caret", "class", "rpart", "ranger", "tidylog",
                            "conflicted", "doParallel", "patchwork", "boot", "glmnet", "cobalt",
                            "forcats", "tidyr", "splines", "car", "furrr", "tidymodels", "foreach"))

source("functions.R")
source("")

# Set up multisession parallel processing
plan(multisession, rscript_libs = *)

# Set seed
set.seed(42)

# Prefer tidylog and dplyr
conflicted::conflict_prefer_all("dplyr", c("tidylog", "gtsummary", "stats", "tidyr"))
conflicted::conflicts_prefer(dplyr::lag)

# Define main pipeline ---------------------------------------------------------

list(
  
#####################################################################################################
### LOAD AND CLEAN DATA #############################################################################
#####################################################################################################
  
# Get file paths
  tar_target(path_data_ons_ls_raw, here(""),
             format = "file"),
  
  tar_target(path_data_pm25_origin_destination_1991_raw, here(""),
             format = "file"),
  
  tar_target(path_data_pm25_origin_destination_2001_raw, here(""),
             format = "file"),
  
  tar_target(path_data_pm25_origin_destination_2011_raw, here(""),
             format = "file"),
  
  tar_target(path_data_pm25_a_bins, here(""),
             format = "file"),
  
  tar_target(path_data_pm25_tfl_bins, here(""),
  
  tar_target(path_data_time_tfl_bins, here(""),
             format = "file"),

# Load and clean raw ONS-LS data
  
  tar_target(data_ons_ls_raw, read_dta(path_data_ons_ls_raw) %>%
                  as_tibble()),
  
  tar_target(data_ons_ls_cleaned, clean_data_ons_ls(data_ons_ls_raw)),
  
  # Merge exposure data
  tar_target(data_ons_ls_cleaned_pm25, merge_data_ons_pm25_exposure(path_data_pm25_origin_destination_1991_raw = path_data_pm25_origin_destination_1991_raw,
                                                                    path_data_pm25_origin_destination_2001_raw = path_data_pm25_origin_destination_2001_raw,
                                                                    path_data_pm25_origin_destination_2011_raw = path_data_pm25_origin_destination_2011_raw,
                                                                    path_data_pm25_a_bins = path_data_pm25_a_bins,
                                                                    path_data_pm25_tfl_bins = path_data_pm25_tfl_bins,
                                                                    path_data_time_tfl_bins = path_data_time_tfl_bins,
                                                                    pm25_a_var = "pm25_a_b",
                                                                    pm25_tfl_var = "pm25_tfl_b",
                                                                    time_tfl_var = "time_tfl_b",
                                                                    data_ons_ls_cleaned = data_ons_ls_cleaned)),
  
  tar_target(data_ons_ls_cleaned_pm25_long, pivot_longer(data_ons_ls_cleaned_pm25,
                                                       ends_with(c("1991", "2001", "2011")), 
                                                       names_to = c(".value", "census_wave"), 
                                                       names_pattern = "(.*)_(.*)") %>%
               
               # Create time intervals based on individual age at end of Census year to allow time-varying covariates.
               # If between 1991-2001 or 2001-2011, end of interval = start of interval + 9, if after 2011 then
               # end of interval = age at censor (i.e. when the individual stopped being observed)
               mutate(census_wave = as.numeric(census_wave),
                      interval_start = census_wave - year_of_birth,
                      interval_end = if_else(census_wave %in% c(1991, 2001), interval_start + 9, age_at_censor)) %>%
               
               # If imputed age at start of interval is larger than age of censoring, remove row
               filter(age_at_censor >= interval_start) %>%
               
               # If interval_end = interval_start (i.e. died in same year as observed in Census, add 1 to interval_end (to avoid NAs))
               mutate(interval_end = if_else(interval_end == interval_start, interval_end + 1, interval_end))),
  
  ###################################################################################################################################
  ### MAKE DATA SUBSETS READY FOR ANALYSIS ##########################################################################################
  ###################################################################################################################################
  
  # In this section, we generate two cohorts: people taking the tube in 1991 with available PM2.5 exposure data,
  # and people taking either the tube or train in 1991 with available PM2.5 exposure data. We also generate
  # two further 'multi-wave datasets which have the same individuals, but include covariates from multiple Census waves
  # i.e. 2001 and 2011
  
  # Make cohort of 1991 tube commuters
  tar_target(data_underground_commuters_1991, data_ons_ls_cleaned_pm25_long %>%
               
               filter(in_census == 1,
                      census_wave == 1991, 
                      !is.na(cumulative_pm25_tfl),
                      transit == "Underground") %>%
               
               # Select outcome data and covariates
               select(coreno, year_of_death, dead_at_censor, plausible_dead_at_censor, age_at_censor, sex, age, cancer_at_censor, year_of_first_cancer,
                      plausible_cancer_at_censor, year_of_first_plausible_cancer, ethnicity:occupation_major_group, 
                      social_class, marital_status, pm25_a_mid, time_tfl_mid, pm25_tfl_mid, cumulative_pm25_tfl) %>%
               
               # Filter observations with missing covariates
               filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status),
                        ~ !is.na(.))
               ) %>%
               
               # Get rid of unused factors
               mutate(across(where(is.factor), fct_drop)) %>%
               
               # Generate 'time_at_death_censor',  'time_at_cancer_censor', and 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               mutate(time_at_death_censor = if_else(is.na(year_of_death), 
                                               max(year_of_death, na.rm = TRUE) - 1991,
                                               year_of_death - 1991),
                      
                      time_at_cancer_censor = if_else(is.na(year_of_first_cancer), 
                                                     max(year_of_first_cancer, na.rm = TRUE) - 1991,
                                                     year_of_first_cancer - 1991),
                      
                      time_at_plausible_cancer_censor = if_else(is.na(year_of_first_plausible_cancer), 
                                                      max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991,
                                                      year_of_first_plausible_cancer - 1991)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 0, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 0, NA, time_at_plausible_cancer_censor))
             ),
  
  # Make dataset of active commuters either using tube or train in 1991 (note here we filter 
  # only train commuters with available cumulative PM2.5 TfL exposure data, as this implies
  # that these commuters had at least some probability of commuting by tube in 1991, satisfying
  # structural positivity
  tar_target(data_underground_train_commuters_1991,
             
             data_ons_ls_cleaned_pm25_long %>%
               
               filter(in_census == 1,
                      census_wave == 1991, 
                      !is.na(cumulative_pm25_tfl),
                      transit %in% c("Underground",
                                     "Train")) %>%
               
               # Select outcome data and covariates
               select(coreno, year_of_death, dead_at_censor, plausible_dead_at_censor, transit, age_at_censor, sex, age, cancer_at_censor, year_of_first_cancer,
                      plausible_cancer_at_censor, year_of_first_plausible_cancer, ethnicity:occupation_major_group, social_class, 
                      marital_status, pm25_a_mid, cumulative_pm25_tfl) %>%
               
               # Filter observations with missing covariates
               filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status),
                        ~ !is.na(.))
               ) %>%
               
               # Get rid of unused factors
               mutate(across(where(is.factor), fct_drop)) %>%
               
               # Generate exposure variable called "underground" equal to 1 if the
               # individual used the underground and 0 if not
               mutate(underground = factor(if_else(
                   transit == "Underground", 1, 0)
                 )) %>%
               
               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               mutate(time_at_death_censor = if_else(is.na(year_of_death), 
                                                     max(year_of_death, na.rm = TRUE) - 1991,
                                                     year_of_death - 1991),
                      
                      time_at_cancer_censor = if_else(is.na(year_of_first_cancer), 
                                                      max(year_of_first_cancer, na.rm = TRUE) - 1991,
                                                      year_of_first_cancer - 1991),
                      
                      time_at_plausible_cancer_censor = if_else(is.na(year_of_first_plausible_cancer), 
                                                                max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991,
                                                                year_of_first_plausible_cancer - 1991)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 0, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 0, NA, time_at_plausible_cancer_censor))
  ),
  
  # Generate multi-wave cohort of underground commuters in 1991
  tar_target(data_underground_commuters_1991_multi_wave,
             
             data_ons_ls_cleaned_pm25 %>%
               
               # Extract cohort of active tube or train commuters in 1991 with available TfL exposure data 
               filter(in_census_1991 == 1,
                      !is.na(cumulative_pm25_tfl_1991),
                      transit_1991 %in% c("Underground")) %>%
               
               # Select outcome, treatment variables and covariates
               select(coreno, dead_at_censor, plausible_dead_at_censor, cancer_at_censor, plausible_cancer_at_censor,
                      year_of_death, year_of_first_cancer, year_of_first_plausible_cancer, starts_with("transit"), starts_with("in_census"),
                      starts_with("cumulative_pm25_tfl"), starts_with(c("sex", 
                                                                        "ethnicity", 
                                                                        "tenure", 
                                                                        "distance_to_work", 
                                                                        "long_term_illness", 
                                                                        "car_access", 
                                                                        "econ_activity",
                                                                        "social_class", 
                                                                        "marital_status", 
                                                                        "pm25_a_mid",
                                                                        "time_tfl_mid",
                                                                        "age"))) %>%
               
               # Filter NA values in 1991 covariates
               filter(if_all(ends_with("1991"), ~ !is.na(.))) %>%
               
               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               mutate(time_at_death_censor = if_else(is.na(year_of_death), 
                                                     max(year_of_death, na.rm = TRUE) - 1991,
                                                     year_of_death - 1991),
                      
                      time_at_cancer_censor = if_else(is.na(year_of_first_cancer), 
                                                      max(year_of_first_cancer, na.rm = TRUE) - 1991,
                                                      year_of_first_cancer - 1991),
                      
                      time_at_plausible_cancer_censor = if_else(is.na(year_of_first_plausible_cancer), 
                                                                max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991,
                                                                year_of_first_plausible_cancer - 1991)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 0, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 0, NA, time_at_plausible_cancer_censor))),
  
  # Generate multi-wave cohort of underground and train commuters in 1991
  tar_target(data_underground_train_commuters_1991_multi_wave,
             
             data_ons_ls_cleaned_pm25 %>%
               
               # Extract cohort of active tube or train commuters in 1991 with available TfL exposure data 
               filter(in_census_1991 == 1,
                      !is.na(cumulative_pm25_tfl_1991),
                      transit_1991 %in% c("Underground",
                                          "Train")) %>%
               
               # Select outcome, treatment variables and covariates
               select(coreno, dead_at_censor, plausible_dead_at_censor, cancer_at_censor, plausible_cancer_at_censor,
                      year_of_death, year_of_first_cancer, year_of_first_plausible_cancer, starts_with("transit"), starts_with("in_census"),
                      starts_with("cumulative_pm25_tfl"), starts_with(c("sex", 
                                                                        "ethnicity", 
                                                                        "tenure", 
                                                                        "distance_to_work", 
                                                                        "long_term_illness", 
                                                                        "car_access", 
                                                                        "econ_activity",
                                                                        "social_class", 
                                                                        "marital_status", 
                                                                        "pm25_a_mid",
                                                                        "age"))) %>%
               
               # Filter NA values in 1991 covariates
               filter(if_all(ends_with("1991"), ~ !is.na(.))) %>%
               
               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               mutate(time_at_death_censor = if_else(is.na(year_of_death), 
                                                     max(year_of_death, na.rm = TRUE) - 1991,
                                                     year_of_death - 1991),
                      
                      time_at_cancer_censor = if_else(is.na(year_of_first_cancer), 
                                                      max(year_of_first_cancer, na.rm = TRUE) - 1991,
                                                      year_of_first_cancer - 1991),
                      
                      time_at_plausible_cancer_censor = if_else(is.na(year_of_first_plausible_cancer), 
                                                                max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991,
                                                                year_of_first_plausible_cancer - 1991)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 0, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 0, NA, time_at_plausible_cancer_censor))),
  
  # Generate IPW version of multi-wave dataset
  tar_target(data_underground_train_commuters_1991_ipw_multi_wave,
             
             make_data_underground_train_multi_wave_ipw(data = data_underground_train_commuters_1991_multi_wave,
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
                                                        method = "glmnet",
                                                        family = "binomial")
             ),
  
  # Estimate IPW for 1991 underground vs. train cohort 
  tar_target(data_underground_train_commuters_1991_ipw, 
             estimate_inverse_probability_weights(
               data = data_underground_train_commuters_1991, 
               exposure_var = underground, 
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
               method = "glmnet",
               family = "binomial",
               parallelise = FALSE, 
               stabilise_ipw = TRUE)
             ),
  
  ### Generate list of bootstrap replications of main analysis cohorts to pass to survival curve bootstrap functions
  tar_target(list_data_bootstrap_underground_commuters_1991, 
             
             get_bootstrap_replications(data = data_underground_commuters_1991,
                                        n_bootstrap_samples = 999)
             ),
  
  tar_target(list_data_bootstrap_underground_commuters_multi_wave, 
             
             get_bootstrap_replications(data = data_underground_commuters_1991_multi_wave,
                                        n_bootstrap_samples = 999)
  ),
  
  tar_target(list_data_bootstrap_underground_train_commuters_1991, 
             
             get_bootstrap_replications(data = data_underground_train_commuters_1991,
                                        n_bootstrap_samples = 999)
  ),
  
  tar_target(list_data_bootstrap_underground_train_commuters_multi_wave, 
             
             get_bootstrap_replications(data = data_underground_train_commuters_1991_multi_wave,
                                        n_bootstrap_samples = 999)
             
  ),
  
  # Append IPW to the list of bootstrapped datasets for train vs. tube 1991 and multi wave
  tar_target(list_data_bootstrap_underground_train_commuters_1991_ipw, 
             
             future_map(list_data_bootstrap_underground_train_commuters_1991, .options = furrr_options(seed = TRUE),
                        
                        function(data){
                          
                          data_ipw <- estimate_inverse_probability_weights(data = data,
                                                                           exposure_var = underground,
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
                                                                           method = "glmnet",
                                                                           train_test_split = 0.8,
                                                                           n_folds = 10,
                                                                           parallelise = FALSE,
                                                                           stabilise_ipw = TRUE,
                                                                           family = "binomial")
                          
                          return(data_ipw)
                          
                        })
             ),
  
  tar_target(list_data_bootstrap_underground_train_commuters_multi_wave_ipw, 
             
             future_map(list_data_bootstrap_underground_train_commuters_multi_wave, .options = furrr_options(seed = TRUE),
                        
                        function(data){
                          
                          data_ipw <- make_data_underground_train_multi_wave_ipw(data = data,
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
                                                                           method = "glmnet",
                                                                           parallelise = FALSE,
                                                                           family = "binomial")
                          
                          return(data_ipw)
                          
                        })
  ),
  
  ################################################################################################################################
  ### DIAGNOSTICS FROM IPW ESTIMATION ############################################################################################
  ################################################################################################################################
  
  ### Tube vs. train, 1991
  
  # 'Love' plot of covariate balance in unweighted/weighted sample 
  tar_target(love_plot_data_underground_train_commuters_1991_ipw,
             
             love.plot(underground ~ sex + ethnicity + tenure + distance_to_work +
                          long_term_illness + car_access + econ_activity
                        + social_class + marital_status + pm25_a_mid + age,
                        data = data_underground_train_commuters_1991_ipw,
                        treat = data_underground_train_commuters_1991_ipw$underground,
                        weights = data_underground_train_commuters_1991_ipw$ipw,
                        binary = "std",
                        thresholds = c(m = 0.05),
                        var.names = c("sex_Male" = "Sex: Male",
                                      "ethnicity_White" = "Ethnicity: White",
                                      "ethnicity_Asian" = "Asian",
                                      "ethnicity_Black" = "Black",
                                      "ethnicity_Mixed" = "Mixed",
                                      "ethnicity_Other" = "Other ethnicity",
                                      "tenure_Owner occupier" = "Tenure: Owner occupier",
                                      "tenure_Private rent" = "Private rent",
                                      "tenure_Social rent" = "Social rent",
                                      "tenure_Other" = "Other tenure",
                                      "distance_to_work_<2km" = "Distance to work: <2km",
                                      "distance_to_work_2-4km" = "2-4km",
                                      "distance_to_work_5-9km" = "5-9km",
                                      "distance_to_work_10-19km" = "10-19km",
                                      "distance_to_work_20-29km" = "20-29km",
                                      "distance_to_work_30-39km" = "30-39km",
                                      "distance_to_work_>40km" = ">40km",
                                      "distance_to_work_Other" = "Other distance to work",
                                      "long_term_illness" = "Long-term illness",
                                      "car_access" = "Car access",
                                      "econ_activity_Employed - Full time" = "Employed - Full time",
                                      "econ_activity_Employed - Part time" = "Employed - Part time",
                                      "econ_activity_Self employed" = "Self-employed",
                                      "econ_activity_Student" = "Student",
                                      "econ_activity_Other active" = "Other active",
                                      "econ_activity_Inactive" = "Inactive",
                                      "social_class_Professional" = "Social class: Professional",
                                      "social_class_Managerial/technical" = "Managerial/technical",
                                      "social_class_Skilled - non-manual" = "Skilled - non-manual",
                                      "social_class_Skilled - manual" = "Skilled - manual",
                                      "social_class_Partly skilled" = "Partly skilled",
                                      "social_class_Unskilled" = "Unskilled",
                                      "marital_status_Single" = "Marital Status: Single",
                                      "marital_status_Married/civil partnership" = "Married/civil partnership",
                                      "marital_status_Divorced/separated" = "Divorced/separated",
                                      "marital_status_Widowed/surviving partner" = "Widowed/surviving partner",
                                      "pm25_a_mid" = "Ambient PM2.5",
                                      "age" = "Age"),
                        sample.names = c("Unweighted", "Weighted")) +
                
                scale_colour_manual(values = cbb_palette) +
                
                plot_opts +
                
                theme(legend.position = "bottom",
                      legend.text = element_text(size = 12))
  ),
  
  ### Tube vs. train, 2001
  
  # 'Love' plot of covariate balance in unweighted/weighted sample 
  tar_target(love_plot_data_underground_train_commuters_ipw_multi_wave_2001,
             
             (love.plot(underground_2001 ~ sex_2001 + ethnicity_2001 + tenure_2001 + distance_to_work_2001 +
                          long_term_illness_2001 + car_access_2001 + econ_activity_2001
                        + social_class_2001 + marital_status_2001 + pm25_a_mid_2001 + age_2001 + transit_1991,
                        data = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2001)),
                        treat = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2001))$underground,
                        weights = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2001))$ipw_2001 * filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2001))$ipw_1991,
                        binary = "std",
                        thresholds = c(m = 0.05),
                        var.names = c("sex_2001_Male" = "Sex: Male",
                                      "ethnicity_2001_White" = "Ethnicity: White",
                                      "ethnicity_2001_Asian" = "Asian",
                                      "ethnicity_2001_Black" = "Black",
                                      "ethnicity_2001_Mixed" = "Mixed",
                                      "ethnicity_2001_Other" = "Other ethnicity",
                                      "tenure_2001_Owner occupier" = "Tenure: Owner occupier",
                                      "tenure_2001_Private rent" = "Private rent",
                                      "tenure_2001_Social rent" = "Social rent",
                                      "tenure_2001_Other" = "Other tenure",
                                      "distance_to_work_2001_<2km" = "Distance to work: <2km",
                                      "distance_to_work_2001_2-4km" = "2-4km",
                                      "distance_to_work_2001_5-9km" = "5-9km",
                                      "distance_to_work_2001_10-19km" = "10-19km",
                                      "distance_to_work_2001_20-29km" = "20-29km",
                                      "distance_to_work_2001_30-39km" = "30-39km",
                                      "distance_to_work_2001_>40km" = ">40km",
                                      "distance_to_work_2001_Other" = "Other distance to work",
                                      "long_term_illness_2001" = "Long-term illness",
                                      "car_access_2001" = "Car access",
                                      "econ_activity_2001_Employed - Full time" = "Employed - Full time",
                                      "econ_activity_2001_Employed - Part time" = "Employed - Part time",
                                      "econ_activity_2001_Self employed" = "Self-employed",
                                      "econ_activity_2001_Student" = "Student",
                                      "econ_activity_2001_Other active" = "Other active",
                                      "econ_activity_2001_Inactive" = "Inactive",
                                      "social_class_2001_Professional" = "Social class: Professional",
                                      "social_class_2001_Managerial/technical" = "Managerial/technical",
                                      "social_class_2001_Skilled - non-manual" = "Skilled - non-manual",
                                      "social_class_2001_Skilled - manual" = "Skilled - manual",
                                      "social_class_2001_Partly skilled" = "Partly skilled",
                                      "social_class_2001_Unskilled" = "Unskilled",
                                      "marital_status_2001_Single" = "Marital Status: Single",
                                      "marital_status_2001_Married/civil partnership" = "Married/civil partnership",
                                      "marital_status_2001_Divorced/separated" = "Divorced/separated",
                                      "marital_status_2001_Widowed/surviving partner" = "Widowed/surviving partner",
                                      "pm25_a_mid_2001" = "Ambient PM2.5",
                                      "age_2001" = "Age",
                                      "transit_1991_Underground" = "Underground commuter 1991"),
                        sample.names = c("Unweighted", "Weighted")) +
                
                scale_colour_manual(values = cbb_palette) +
                
                ggtitle("Covariate balance - Underground vs. train cohort, 2001") + 
                
                plot_opts +
                
                theme(legend.position = "right")) %>% 
               
               ggsave("Output/Figures/IPW diagnostics/love_plot_data_underground_train_commuters_2001_ipw.png", ., width = 8, height = 8, create.dir = TRUE),
             format = "file"
  ),
  
  ### Tube vs. train, 2011
  
  # 'Love' plot of covariate balance in unweighted/weighted sample 
  tar_target(love_plot_data_underground_train_commuters_ipw_multi_wave_2011,
             
             (love.plot(underground_2011 ~ sex_2011 + ethnicity_2011 + tenure_2011 + distance_to_work_2011 +
                          long_term_illness_2011 + car_access_2011 + econ_activity_2011
                        + social_class_2011 + marital_status_2011 + pm25_a_mid_2011 + age_2011 + transit_1991 + transit_2001,
                        data = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2011)),
                        treat = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2011))$underground,
                        weights = filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2011))$ipw_2011 * filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2011))$ipw_2001 * filter(data_underground_train_commuters_1991_ipw_multi_wave, !is.na(ipw_2011))$ipw_1991,
                        binary = "std",
                        thresholds = c(m = 0.05),
                        var.names = c("sex_2011_Male" = "Sex: Male",
                                      "ethnicity_2011_White" = "Ethnicity: White",
                                      "ethnicity_2011_Asian" = "Asian",
                                      "ethnicity_2011_Black" = "Black",
                                      "ethnicity_2011_Mixed" = "Mixed",
                                      "ethnicity_2011_Other" = "Other ethnicity",
                                      "tenure_2011_Owner occupier" = "Tenure: Owner occupier",
                                      "tenure_2011_Private rent" = "Private rent",
                                      "tenure_2011_Social rent" = "Social rent",
                                      "tenure_2011_Other" = "Other tenure",
                                      "distance_to_work_2011_<2km" = "Distance to work: <2km",
                                      "distance_to_work_2011_2-4km" = "2-4km",
                                      "distance_to_work_2011_5-9km" = "5-9km",
                                      "distance_to_work_2011_10-19km" = "10-19km",
                                      "distance_to_work_2011_20-29km" = "20-29km",
                                      "distance_to_work_2011_30-39km" = "30-39km",
                                      "distance_to_work_2011_>40km" = ">40km",
                                      "distance_to_work_2011_Other" = "Other distance to work",
                                      "long_term_illness_2011" = "Long-term illness",
                                      "car_access_2011" = "Car access",
                                      "econ_activity_2011_Employed - Full time" = "Employed - Full time",
                                      "econ_activity_2011_Employed - Part time" = "Employed - Part time",
                                      "econ_activity_2011_Self employed" = "Self-employed",
                                      "econ_activity_2011_Student" = "Student",
                                      "econ_activity_2011_Other active" = "Other active",
                                      "econ_activity_2011_Inactive" = "Inactive",
                                      "social_class_2011_Professional" = "Social class: Professional",
                                      "social_class_2011_Managerial/technical" = "Managerial/technical",
                                      "social_class_2011_Skilled - non-manual" = "Skilled - non-manual",
                                      "social_class_2011_Skilled - manual" = "Skilled - manual",
                                      "social_class_2011_Partly skilled" = "Partly skilled",
                                      "social_class_2011_Unskilled" = "Unskilled",
                                      "marital_status_2011_Single" = "Marital Status: Single",
                                      "marital_status_2011_Married/civil partnership" = "Married/civil partnership",
                                      "marital_status_2011_Divorced/separated" = "Divorced/separated",
                                      "marital_status_2011_Widowed/surviving partner" = "Widowed/surviving partner",
                                      "pm25_a_mid_2011" = "Ambient PM2.5",
                                      "age_2011" = "Age",
                                      "transit_1991_Underground" = "Underground commuter 1991",
                                      "transit_2001_Underground" = "Underground commuter 2001"),
                        sample.names = c("Unweighted", "Weighted")) +
                
                scale_colour_manual(values = cbb_palette) +
                
                ggtitle("Covariate balance - Underground vs. train cohort, 2011") + 
                
                plot_opts +
                
                theme(legend.position = "right")) %>% 
               
               ggsave("Output/Figures/IPW diagnostics/love_plot_data_underground_train_commuters_2011_ipw.png", ., width = 8, height = 8, create.dir = TRUE),
             format = "file"
  ),
  
  ######################################################################################################################################
  ### MAKE SUMMARY TABLES ##############################################################################################################
  ######################################################################################################################################
  
  # Descriptive stats by commute mode - 1991
  tar_target(tbl_descriptives_by_commute_mode_1991, data_underground_train_commuters_1991 %>%
               
               tbl_summary(include = c(age,
                                       sex,
                                       ethnicity,
                                       tenure, 
                                       distance_to_work, 
                                       long_term_illness, 
                                       car_access,
                                       econ_activity,
                                       social_class,
                                       marital_status), 
                           
                           label = list(age = "Age",
                                        sex = "Sex",
                                        ethnicity = "Ethnicity",
                                        tenure = "Tenure",
                                        distance_to_work = "Distance to work",
                                        long_term_illness = "Long term illness",
                                        car_access = "Car access",
                                        econ_activity = "Economic activity",
                                        social_class = "Social class",
                                        marital_status = "Marital status",
                                        pm25_a_mid = "Estimated ambient PM2.5"),
                           
                           missing = "ifany", 
                           digits = list(all_categorical() ~ c(0, 0)),
                           by = "transit",
                           statistic = list(
                             all_continuous() ~ "{mean}",
                             all_categorical() ~ "{n} ({p}%)"
                             )
                           ) %>%
               
               modify_spanning_header(all_stat_cols() ~ "**Commute mode in 1991**") %>%
               
               modify_table_body(~ .x %>%
                                   mutate(
                                     across(starts_with("stat_"), ~ censor_n(.x, cutoff = 10))
                                   )) %>%
               
               modify_header(all_stat_cols() ~ "**{level}**") %>%
               
               as_gt() %>%
               
               tab_header("Descriptive statistics - Underground vs. train cohort") %>%
               
               gtsave("For publication/Main/Table_1.docx")
             ),
  
  # Summary table of covariates by commute average PM2.5 exposure quintile, 1991
  tar_target(tbl_descriptives_by_pm25_bin_1991, data_underground_commuters_1991 %>%
               
               # Generate cumulative PM2.5 exposure quintiles for table
               mutate(cumulative_pm25_tfl_quintile = ntile(cumulative_pm25_tfl, 5)) %>%
               
               tbl_summary(include = c(age,
                                       sex,
                                       ethnicity,
                                       tenure, 
                                       distance_to_work, 
                                       long_term_illness, 
                                       car_access,
                                       econ_activity,
                                       social_class,
                                       marital_status,
                                       pm25_a_mid,
                                       pm25_tfl_mid,
                                       time_tfl_mid,
                                       cumulative_pm25_tfl), 
                           
                           label = list(age = "Age",
                                        sex = "Sex",
                                        ethnicity = "Ethnicity",
                                        tenure = "Tenure",
                                        distance_to_work = "Distance to work",
                                        long_term_illness = "Long term illness",
                                        car_access = "Car access",
                                        econ_activity = "Economic activity",
                                        social_class = "Social class",
                                        marital_status = "Marital status",
                                        pm25_a_mid = "Estimated ambient PM2.5",
                                        pm25_tfl_mid = "Estimated average TfL PM2.5 exposure",
                                        time_tfl_mid = "Estimated travel time on TfL (seconds)",
                                        cumulative_pm25_tfl = "Estimated cumulative\nPM2.5 exposure"),
                           
                           missing = "ifany", 
                           digits = list(all_categorical() ~ c(0, 0)),
                           by = "cumulative_pm25_tfl_quintile",
                           statistic = list(
                             all_continuous() ~ "{mean}",
                             all_categorical() ~ "{n} ({p}%)"
                           )
               ) %>%
               
               modify_table_body(~ .x %>%
                                   mutate(
                                     across(starts_with("stat_"), ~ censor_n(.x, cutoff = 10))
                                   )) %>%
               
               modify_spanning_header(all_stat_cols() ~ "**Cumulative TfL PM2.5 quintile**") %>%
               
               modify_header(all_stat_cols() ~ "**{level}**") %>%
               
               as_gt() %>%
               
               tab_header("Descriptive statistics - Underground cohort") %>%
               
               gtsave("For publication/Main/Table_2.docx"),
             format = "file"
             ),
  
  ###########################################################################################################################################
  ### MAKE SUMMARY FIGURES ##################################################################################################################
  ###########################################################################################################################################
  
  # Histogram of cumulative commute PM2.5 exposure, tube commuter cohort --------------------------------------------------------------------
  tar_target(plot_bins_cumulative_pm25_tube_cohort_1991, data_underground_commuters_1991 %>%
                                                            
                                                            mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl, n = 40)) %>%
                                                            
                                                            summarise(cumulative_pm25_tfl = mean(cumulative_pm25_tfl), .by = cumulative_pm25_tfl_b) %>%
                                                         
                                                         # Generate TfL PM exposure quintiles
                                                         ggplot() +
                                                         
                                                         geom_point(aes(x = cumulative_pm25_tfl_b,
                                                                            y = cumulative_pm25_tfl),
                                                                        colour = "#0072B2") +
                                                         
                                                         plot_opts +
                                                           
                                                           labs(x = expression(bold("Cumulative commute"~PM[2.5]~"exposure bin")),
                                                                y = expression(bold(atop("Cumulative commute",PM[2.5]~"exposure"))))
             ),
  
  tar_target(plot_bins_avg_pm25_tube_cohort_1991, data_underground_commuters_1991 %>%
               
               mutate(pm25_tfl_b = ntile(pm25_tfl_mid, n = 40)) %>%
               
               summarise(pm25_tfl_mid = mean(pm25_tfl_mid), .by = pm25_tfl_b) %>%
               
               # Generate TfL PM exposure quintiles
               ggplot() +
               
               geom_point(aes(x = pm25_tfl_b,
                              y = pm25_tfl_mid),
                          colour = "#0072B2") +
               
               # Intercept for WHO 24-hour AQ guideline
               geom_hline(yintercept = 15, linetype = "dashed") +
               
               annotate("text",
                        x = 35,
                        y = 40,
                        label = "WHO 24-hour guideline") +
               
               plot_opts +
               
               labs(x = expression(bold("Average commute"~PM[2.5]~"exposure bin")),
                    y = expression(bold(atop("Average commute", ~PM[2.5]~"exposure" ~("\u03bc"*g/m^3)))))
  ),
  
  tar_target(plot_bins_time_tfl_tube_cohort_1991, data_underground_commuters_1991 %>%
               
               mutate(time_tfl_b = ntile(time_tfl_mid, n = 20)) %>%
               
               # Mean travel time in minutes
               summarise(time_tfl_mid = mean(time_tfl_mid) / 60, .by = time_tfl_b) %>%
               
               # Generate TfL PM exposure quintiles
               ggplot() +
               
               geom_point(aes(x = time_tfl_b,
                              y = time_tfl_mid),
                          colour = "#0072B2") +
               
               plot_opts +
               
               ylim(0, 90) +
               
               labs(x = "Average commute time bin",
                    y = "Average commute\ntime (minutes)")
  ),
  
  tar_target(plot_bins_pm25_a_tube_cohort_1991, data_underground_commuters_1991 %>%
               
               mutate(pm25_a_b = ntile(pm25_a_mid, n = 20)) %>%
               
               summarise(pm25_a_mid = mean(pm25_a_mid), .by = pm25_a_b) %>%
               
               # Generate TfL PM exposure quintiles
               ggplot() +
               
               geom_point(aes(x = pm25_a_b,
                              y = pm25_a_mid),
                          colour = "#0072B2") +
               
               plot_opts +
               
               ylim(0, 15) +
               
               labs(x = "Average ambient PM2.5 bin",
                    y = "Average\nambient PM2.5")
  ),
  
  ##############################################################################################################################################
  ### ESTIMATION OF UNWEIGHTED + IP WEIGHTED SURVIVAL CURVES ###################################################################################
  ##############################################################################################################################################
  
  ### Non-parametric survival curves for mortality outcomes ------------------------------------------------------------------------------------
  
  # Non-parametric survival curve - all-cause mortality, 1991 tube vs. train cohort, unweighted vs. IPW
  tar_target(results_bootstrap_survival_curve_mortality_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = FALSE,
               time_var = time_at_death_censor,
               event_var = dead_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 26,
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2)
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = TRUE,
               time_var = time_at_death_censor,
               event_var = dead_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 26,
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
               method = "glmnet",
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2,
               family = "binomial")
  ),
  
  ### Plausible mortality outcomes -----------------------------------------------------------------------------------------
  
  # Non-parametric survival curve - plausible mortality, 1991 tube vs. train cohort, unweighted vs. IPW
  tar_target(results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = FALSE,
               time_var = time_at_death_censor,
               event_var = plausible_dead_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 26,
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2)
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = TRUE,
               time_var = time_at_death_censor,
               event_var = plausible_dead_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 26,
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
               method = "glmnet",
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2,
               family = "binomial")
  ),
  
  ### Non-parametric survival curves for 'any cancer' outcomes -------------------------------------------------------------
  
  # Non-parametric survival curve - any cancer, 1991 tube vs. train cohort, unweighted vs. IPW
  tar_target(results_bootstrap_survival_curve_cancer_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = FALSE,
               time_var = time_at_cancer_censor,
               event_var = cancer_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 24,
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2)
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = TRUE,
               time_var = time_at_cancer_censor,
               event_var = cancer_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 24,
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
               method = "glmnet",
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 2,
               family = "binomial")
  ),
  
  ### Non-parametric survival curves for plausible cancer outcomes ---------------------------------------------------------
  
  # Non-parametric survival curve - any cancer, 1991 tube vs. train cohort, unweighted vs. IPW
  tar_target(results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = FALSE,
               time_var = time_at_plausible_cancer_censor,
               event_var = plausible_cancer_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 24,
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 5)
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991, 
             
             get_results_bootstrap_nonparametric_survival_curve(
               list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
               weighted = TRUE,
               time_var = time_at_plausible_cancer_censor,
               event_var = plausible_cancer_at_censor,
               exposure_var = underground,
               t_start = 0,
               t_end = 24,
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
               method = "glmnet",
               aggregate_across_years = TRUE,
               n_years_to_aggregate = 5,
               family = "binomial")
  ),
  
  ##########################################################################################################################
  ### G-FORMULA METHODS TO CONSTRUCT SURVIVAL CURVES #######################################################################
  ##########################################################################################################################
  
  ### 1. Mortality outcomes ------------------------------------------------------------------------------------------------
  
  # Tube vs. train, full cohort
  tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
             
             get_bootstrap_survival_curve_g_formula(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
                                                    time_var = time_at_death_censor,
                                                    event_var = dead_at_censor,
                                                    treated_var = underground,
                                                    linear_predictors = c("underground",
                                                                          "sex", 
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
                                                    t_start = 0,
                                                    t_end = 26,
                                                    parallelise = FALSE,
                                                    aggregate_across_years = TRUE,
                                                    n_years_to_aggregate = 2,
                                                    family = "binomial"
             )
  ),
  
  ### Plausible mortality outcomes --------------------------------------------------------------------------------------
  
  # Tube vs. train, full cohort
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
             
             get_bootstrap_survival_curve_g_formula(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
                                          time_var = time_at_death_censor,
                                          event_var = plausible_dead_at_censor,
                                          treated_var = underground,
                                          linear_predictors = c("underground",
                                                                "sex", 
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
                                          t_start = 0,
                                          t_end = 26,
                                          parallelise = FALSE,
                                          aggregate_across_years = TRUE,
                                          n_years_to_aggregate = 2,
                                          family = "binomial"
             )
  ),
  
  ### Cancer outcomes ---------------------------------------------------------------------------------------------------
  
  # Tube vs. train, full cohort
  tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
             
             get_bootstrap_survival_curve_g_formula(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
                                          time_var = time_at_cancer_censor,
                                          event_var = cancer_at_censor,
                                          treated_var = underground,
                                          linear_predictors = c("underground",
                                                                "sex", 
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
                                          t_start = 0,
                                          t_end = 24,
                                          parallelise = FALSE,
                                          aggregate_across_years = TRUE,
                                          n_years_to_aggregate = 2,
                                          family = "binomial"
             )
  ),
  
  ### Plausible cancer outcomes -----------------------------------------------------------------------------------------
  
  # Tube vs. train, full cohort
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
             
             get_bootstrap_survival_curve_g_formula(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991_ipw,
                                          time_var = time_at_plausible_cancer_censor,
                                          event_var = plausible_cancer_at_censor,
                                          treated_var = underground,
                                          linear_predictors = c("underground",
                                                                "sex", 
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
                                          t_start = 0,
                                          t_end = 24,
                                          parallelise = FALSE,
                                          aggregate_across_years = TRUE,
                                          n_years_to_aggregate = 5,
                                          family = "binomial"
             )
  ),
  
  ##########################################################################################################################
  ### IPW SURVIVAL CURVES - MULTI-WAVE #####################################################################################
  ##########################################################################################################################
  
  ### Weighted survival curves ---------------------------------------------------------------------------------------------
  
  ### Full tube vs. train cohort
  
  # All-cause mortality
  tar_target(results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = FALSE,
                                                                           id_var = id,
                                                                           time_var = time_at_death_censor,
                                                                           event_var = dead_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 26,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
             ),
  
  tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = TRUE,
                                                                           id_var = id,
                                                                           time_var = time_at_death_censor,
                                                                           event_var = dead_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 26,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
  ),
  
  # Plausible mortality
  tar_target(results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = FALSE,
                                                                           id_var = id,
                                                                           time_var = time_at_death_censor,
                                                                           event_var = plausible_dead_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 26,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = TRUE,
                                                                           id_var = id,
                                                                           time_var = time_at_death_censor,
                                                                           event_var = plausible_dead_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 26,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
  ),
  
  # All cancer
  tar_target(results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = FALSE,
                                                                           id_var = id,
                                                                           time_var = time_at_cancer_censor,
                                                                           event_var = cancer_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 24,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = TRUE,
                                                                           id_var = id,
                                                                           time_var = time_at_cancer_censor,
                                                                           event_var = cancer_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 24,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 2,
                                                                           family = "binomial")
             
  ),
  
  # Plausible cancer
  tar_target(results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = FALSE,
                                                                           id_var = id,
                                                                           time_var = time_at_plausible_cancer_censor,
                                                                           event_var = plausible_cancer_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 24,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 5,
                                                                           family = "binomial")
             
  ),
  
  tar_target(results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
             
             get_results_bootstrap_nonparametric_survival_curve_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_multi_wave_ipw,
                                                                           weighted = TRUE,
                                                                           id_var = id,
                                                                           time_var = time_at_plausible_cancer_censor,
                                                                           event_var = plausible_cancer_at_censor,
                                                                           exposure_var = underground,
                                                                           t_start = 0,
                                                                           t_end = 24,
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
                                                                           method = "glmnet",
                                                                           aggregate_across_years = TRUE,
                                                                           n_years_to_aggregate = 5,
                                                                           family = "binomial")
             
  ),
  
  ##########################################################################################################################
  ### G-FORMULA METHODS FOR CONTINUOUS EXPOSURE ############################################################################
  ##########################################################################################################################
  
  ### Static analysis ------------------------------------------------------------------------------------------------------
  
  ### 1. Mortality outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = list_data_bootstrap_underground_commuters_1991,
                                                               time_var = time_at_death_censor,
                                                               event_var = dead_at_censor,
                                                               treated_var = cumulative_pm25_tfl,
                                                               linear_predictors = c("sex", 
                                                                                     "ethnicity",
                                                                                     "age",
                                                                                     "time_tfl_mid", 
                                                                                     "pm25_a_mid"),
                                                               t_start = 0,
                                                               t_end = 26,
                                                               parallelise = FALSE,
                                                               censor_counts_threshold = 10,
                                                               aggregate_across_years = TRUE,
                                                               n_years_to_aggregate = 2,
                                                               exposure_scaling_factor = 0.5,
                                                               family = "binomial")
             ),
  
  ### 2. Plausible mortality outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = list_data_bootstrap_underground_commuters_1991,
                                                               time_var = time_at_death_censor,
                                                               event_var = plausible_dead_at_censor,
                                                               treated_var = cumulative_pm25_tfl,
                                                               linear_predictors = c("sex", 
                                                                                     "ethnicity",
                                                                                     "age",
                                                                                     "time_tfl_mid", 
                                                                                     "pm25_a_mid"),
                                                               t_start = 0,
                                                               t_end = 26,
                                                               parallelise = FALSE,
                                                               censor_counts_threshold = 10,
                                                               aggregate_across_years = TRUE,
                                                               n_years_to_aggregate = 3,
                                                               exposure_scaling_factor = 0.5,
                                                               family = "binomial")
  ),
  
  ### 3. Cancer outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = list_data_bootstrap_underground_commuters_1991,
                                                               time_var = time_at_cancer_censor,
                                                               event_var = cancer_at_censor,
                                                               treated_var = cumulative_pm25_tfl,
                                                               linear_predictors = c("sex", 
                                                                                     "ethnicity",
                                                                                     "age",
                                                                                     "time_tfl_mid", 
                                                                                     "pm25_a_mid"),
                                                               t_start = 0,
                                                               t_end = 24,
                                                               parallelise = FALSE,
                                                               censor_counts_threshold = 10,
                                                               aggregate_across_years = TRUE,
                                                               n_years_to_aggregate = 2,
                                                               exposure_scaling_factor = 0.5,
                                                               family = "binomial")
  ),
  
  ### 4. Plausible cancer outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = list_data_bootstrap_underground_commuters_1991,
                                                               time_var = time_at_plausible_cancer_censor,
                                                               event_var = plausible_cancer_at_censor,
                                                               treated_var = cumulative_pm25_tfl,
                                                               linear_predictors = c("sex", 
                                                                                     "ethnicity",
                                                                                     "age",
                                                                                     "time_tfl_mid", 
                                                                                     "pm25_a_mid"),
                                                               t_start = 0,
                                                               t_end = 24,
                                                               parallelise = FALSE,
                                                               censor_counts_threshold = 10,
                                                               aggregate_across_years = TRUE,
                                                               n_years_to_aggregate = 5,
                                                               exposure_scaling_factor = 0.5,
                                                               family = "binomial")
  ),
  
  ### Sequential analysis --------------------------------------------------------------------------------------------------
  
  ### 1. Mortality outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_commuters_multi_wave,
                                                                        time_var = time_at_death_censor,
                                                                        event_var = dead_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        fixed_predictors = c("age", "sex", "ethnicity"),
                                                                        time_varying_predictors = c("time_tfl_mid", 
                                                                                                    "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 26,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 2,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),
  
  ### 2. Plausible mortality outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_commuters_multi_wave,
                                                                        time_var = time_at_death_censor,
                                                                        event_var = plausible_dead_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        fixed_predictors = c("age", "sex", "ethnicity"),
                                                                        time_varying_predictors = c("time_tfl_mid", 
                                                                                                    "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 26,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 3,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),
  
  ### 3. Cancer outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_commuters_multi_wave,
                                                                        time_var = time_at_cancer_censor,
                                                                        event_var = cancer_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        fixed_predictors = c("age", "sex", "ethnicity"),
                                                                        time_varying_predictors = c("time_tfl_mid", 
                                                                                                    "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 24,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 2,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),
  
  ### 4. Plausible cancer outcomes
  
  tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = list_data_bootstrap_underground_commuters_multi_wave,
                                                                        time_var = time_at_plausible_cancer_censor,
                                                                        event_var = plausible_cancer_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        fixed_predictors = c("age", "sex", "ethnicity"),
                                                                        time_varying_predictors = c("time_tfl_mid", 
                                                                                                    "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 24,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 5,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),

  ### Below section commented out as not currently intended for use
  
  # ##########################################################################################################################
  # ### Generate bootstrap inference for numerator of log-rank statistic from survival curves generated above ################
  # ##########################################################################################################################
  # 
  # ### Unweighted survival curves ###########################################################################################
  # 
  # ### Tube vs. train, 40+ cohort in 1991 -----------------------------------------------------------------------------------
  # 
  # # Mortality
  # tar_target(boot_log_rank_numerator_mortality_tube_vs_train_1991,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_log_rank_numerator,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_log_rank_numerator",
  #                                                                 "nonparametric_survival_curve"),
  #                                         weighted = FALSE,
  #                                         time_var = "time_at_death_censor",
  #                                         event_var = "dead_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 26)
  # ),
  # 
  # # Any cancer
  # tar_target(boot_log_rank_numerator_cancer_tube_vs_train_1991,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_log_rank_numerator,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_log_rank_numerator",
  #                                                                 "nonparametric_survival_curve"),
  #                                         weighted = FALSE,
  #                                         time_var = "time_at_cancer_censor",
  #                                         event_var = "cancer_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 24)
  # ),
  # 
  # ### Weighted survival curves #############################################################################################
  # 
  # ### Tube vs. train, 40+ cohort in 1991 -----------------------------------------------
  # 
  # # Mortality
  # tar_target(boot_log_rank_numerator_mortality_tube_vs_train_1991_ipw,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                 statistic = get_log_rank_numerator,
  #                 R = 999,
  #                 conf_int_type = "perc",
  #                 varlist_for_cluster = c("get_log_rank_numerator",
  #                                         "nonparametric_survival_curve",
  #                                         "estimate_inverse_probability_weights"),
  #                 weighted = TRUE,
  #                 time_var = "time_at_death_censor",
  #                 event_var = "dead_at_censor",
  #                 exposure_var = "underground",
  #                 t_start = 0,
  #                 t_end = 26,
  #                 predictors = c("sex",
  #                                "ethnicity",
  #                                "tenure",
  #                                "distance_to_work",
  #                                "long_term_illness",
  #                                "car_access",
  #                                "econ_activity",
  #                                "social_class",
  #                                "marital_status",
  #                                "pm25_a_mid",
  #                                "age"),
  #                 method = "glmnet",
  #                 parallelise = FALSE,
  #                 stabilise_ipw = TRUE)
  # ),
  # 
  # # Cancer
  # tar_target(boot_log_rank_numerator_cancer_tube_vs_train_1991_ipw,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_log_rank_numerator,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_log_rank_numerator",
  #                                                                 "nonparametric_survival_curve",
  #                                                                 "estimate_inverse_probability_weights"),
  #                                         weighted = TRUE,
  #                                         time_var = "time_at_cancer_censor",
  #                                         event_var = "cancer_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 24,
  #                                         predictors = c("sex",
  #                                                        "ethnicity",
  #                                                        "tenure",
  #                                                        "distance_to_work",
  #                                                        "long_term_illness",
  #                                                        "car_access",
  #                                                        "econ_activity",
  #                                                        "social_class",
  #                                                        "marital_status",
  #                                                        "pm25_a_mid",
  #                                                        "age"),
  #                                         method = "glmnet",
  #                                         parallelise = FALSE,
  #                                         stabilise_ipw = TRUE)
  # ),
  # 
  # ### Generate merged dataframes to pass to plotting function
  # 
  # # Mortality
  # tar_target(data_boot_log_rank_numerator_mortality_tube_vs_train_1991,
  # 
  #            make_dataframe_bootstrap_output_to_plot(
  # 
  #              list_bootstrap_statistics = list(boot_log_rank_numerator_mortality_tube_vs_train_1991,
  #                                               boot_log_rank_numerator_mortality_tube_vs_train_1991_ipw)
  # 
  #              ) %>%
  # 
  #              # Mutate column capturing the weighting scheme - first R rows are unweighted,
  #              # final R rows are IPW
  #              mutate(method = if_else(row_number() <= 999, "Unweighted", "IPW"))
  #            ),
  # 
  # # Cancer
  # tar_target(data_boot_log_rank_numerator_cancer_tube_vs_train_1991,
  #            
  #            make_dataframe_bootstrap_output_to_plot(
  #              
  #              list_bootstrap_statistics = list(boot_log_rank_numerator_cancer_tube_vs_train_1991,
  #                                               boot_log_rank_numerator_cancer_tube_vs_train_1991_ipw)
  #              
  #            ) %>%
  #              
  #              # Mutate column capturing the weighting scheme - first R rows are unweighted,
  #              # final R rows are IPW
  #              mutate(method = if_else(row_number() <= 999, "Unweighted", "IPW"))
  # ),
  # 
  # ##########################################################################################################################
  # ### BOOTSTRAP INFERENCE FOR FINAL PERIOD RISK DIFFERENCE #################################################################
  # ##########################################################################################################################
  # 
  # ### Unweighted survival curves ###########################################################################################
  # 
  # ### Tube vs. train, 40+ cohort in 1991 -----------------------------------------------------------------------------------
  # 
  # # Mortality
  # tar_target(boot_survival_prob_difference_final_period_mortality_tube_vs_train_1991,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_survival_prob_difference_final_period,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_survival_prob_difference_final_period",
  #                                                                 "nonparametric_survival_curve"),
  #                                         weighted = FALSE,
  #                                         time_var = "time_at_death_censor",
  #                                         event_var = "dead_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 26)
  # ),
  # 
  # # Any cancer
  # tar_target(boot_survival_prob_difference_final_period_cancer_tube_vs_train_1991,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_survival_prob_difference_final_period,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_survival_prob_difference_final_period",
  #                                                                 "nonparametric_survival_curve"),
  #                                         weighted = FALSE,
  #                                         time_var = "time_at_cancer_censor",
  #                                         event_var = "cancer_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 24)
  # ),
  # 
  # ### Weighted survival curves #############################################################################################
  # 
  # ### Tube vs. train, 40+ cohort in 1991 -----------------------------------------------
  # 
  # # Mortality
  # tar_target(boot_survival_prob_difference_final_period_mortality_tube_vs_train_1991_ipw,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_survival_prob_difference_final_period,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_survival_prob_difference_final_period",
  #                                                                 "nonparametric_survival_curve",
  #                                                                 "estimate_inverse_probability_weights"),
  #                                         weighted = TRUE,
  #                                         time_var = "time_at_death_censor",
  #                                         event_var = "dead_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 26,
  #                                         predictors = c("sex",
  #                                                        "ethnicity",
  #                                                        "tenure",
  #                                                        "distance_to_work",
  #                                                        "long_term_illness",
  #                                                        "car_access",
  #                                                        "econ_activity",
  #                                                        "social_class",
  #                                                        "marital_status",
  #                                                        "pm25_a_mid",
  #                                                        "age"),
  #                                         method = "glmnet",
  #                                         parallelise = FALSE,
  #                                         stabilise_ipw = TRUE)
  # ),
  # 
  # # Cancer
  # tar_target(boot_survival_prob_difference_final_period_cancer_tube_vs_train_1991_ipw,
  #            bootstrap_statistic_parallel(data = data_underground_train_commuters_1991,
  #                                         statistic = get_survival_prob_difference_final_period,
  #                                         R = 999,
  #                                         conf_int_type = "perc",
  #                                         varlist_for_cluster = c("get_survival_prob_difference_final_period",
  #                                                                 "nonparametric_survival_curve",
  #                                                                 "estimate_inverse_probability_weights"),
  #                                         weighted = TRUE,
  #                                         time_var = "time_at_cancer_censor",
  #                                         event_var = "cancer_at_censor",
  #                                         exposure_var = "underground",
  #                                         t_start = 0,
  #                                         t_end = 24,
  #                                         predictors = c("sex",
  #                                                        "ethnicity",
  #                                                        "tenure",
  #                                                        "distance_to_work",
  #                                                        "long_term_illness",
  #                                                        "car_access",
  #                                                        "econ_activity",
  #                                                        "social_class",
  #                                                        "marital_status",
  #                                                        "pm25_a_mid",
  #                                                        "age"),
  #                                         method = "glmnet",
  #                                         parallelise = FALSE,
  #                                         stabilise_ipw = TRUE)
  # ),
  # 
  # ### Generate merged dataframes to pass to plotting function
  # 
  # # Mortality
  # tar_target(data_boot_survival_prob_difference_final_period_mortality_tube_vs_train_1991,
  #            
  #            make_dataframe_bootstrap_output_to_plot(
  #              
  #              list_bootstrap_statistics = list(boot_survival_prob_difference_final_period_mortality_tube_vs_train_1991,
  #                                               boot_survival_prob_difference_final_period_mortality_tube_vs_train_1991_ipw)
  #              
  #            ) %>%
  #              
  #              # Mutate column capturing the weighting scheme - first R rows are unweighted,
  #              # final R rows are IPW
  #              mutate(method = if_else(row_number() <= 999, "Unweighted", "IPW"))
  # ),
  # 
  # # Cancer
  # tar_target(data_boot_survival_prob_difference_final_period_cancer_tube_vs_train_1991,
  #            
  #            make_dataframe_bootstrap_output_to_plot(
  #              
  #              list_bootstrap_statistics = list(boot_survival_prob_difference_final_period_cancer_tube_vs_train_1991,
  #                                               boot_survival_prob_difference_final_period_cancer_tube_vs_train_1991_ipw)
  #              
  #            ) %>%
  #              
  #              # Mutate column capturing the weighting scheme - first R rows are unweighted,
  #              # final R rows are IPW
  #              mutate(method = if_else(row_number() <= 999, "Unweighted", "IPW"))
  # ),
  
  ##########################################################################################################################
  ### ROBUSTNESS CHECKS ####################################################################################################
  ##########################################################################################################################
  
  ### Tube vs. train cohort ################################################################################################
  
  # 1. Estimate IPW with leave-one-out (LOO) covariates
  tar_target(robustness_survival_prob_difference_final_period_alternate_ipw, get_survival_prob_difference_final_period_alternative_ipw(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991,
                                                                                                                              time_var = time_at_death_censor,
                                                                                                                              event_var = dead_at_censor,
                                                                                                                              exposure_var = underground,
                                                                                                                              t_start = 0,
                                                                                                                              t_end = 26,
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
                                                                                                                              method = "glmnet",
                                                                                                                              aggregate_across_years = T,
                                                                                                                              n_years_to_aggregate = 2,
                                                                                                                              family = "binomial")
             ),
  
  ### Tube cohort ##########################################################################################################
  
  # Estimate survival curves with top 5% of cumulative exposures removed - to deal with potential outliers
  tar_target(robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
                                                                                                     
                                                                                                     function(data){
                                                                                                       data <- data %>% 
                                                                                                         mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl, n = 20)) %>%
                                                                                                         filter(cumulative_pm25_tfl_b != 20)
                                                                                                     }),
                                                                        time_var = time_at_death_censor,
                                                                        event_var = dead_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        linear_predictors = c("sex", 
                                                                                              "ethnicity",
                                                                                              "age",
                                                                                              "time_tfl_mid", 
                                                                                              "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 26,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 2,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),
  
  tar_target(robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
                                                                                                     
                                                                                                     function(data){
                                                                                                       data <- data %>% 
                                                                                                         mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl, n = 20)) %>%
                                                                                                         filter(cumulative_pm25_tfl_b != 20)
                                                                                                     }),
                                                                        time_var = time_at_cancer_censor,
                                                                        event_var = cancer_at_censor,
                                                                        treated_var = cumulative_pm25_tfl,
                                                                        linear_predictors = c("sex", 
                                                                                              "ethnicity",
                                                                                              "age",
                                                                                              "time_tfl_mid", 
                                                                                              "pm25_a_mid"),
                                                                        t_start = 0,
                                                                        t_end = 24,
                                                                        parallelise = FALSE,
                                                                        censor_counts_threshold = 10,
                                                                        aggregate_across_years = TRUE,
                                                                        n_years_to_aggregate = 2,
                                                                        exposure_scaling_factor = 0.5,
                                                                        family = "binomial")
  ),
  
  tar_target(robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
                                                                                                                
                                                                                                                function(data){
                                                                                                                  data <- data %>% 
                                                                                                                    mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl_1991, n = 20)) %>%
                                                                                                                    filter(cumulative_pm25_tfl_b != 20)
                                                                                                                }),
                                                                                   time_var = time_at_death_censor,
                                                                                   event_var = dead_at_censor,
                                                                                   treated_var = cumulative_pm25_tfl,
                                                                                   fixed_predictors = c("age", "sex", "ethnicity"),
                                                                                   time_varying_predictors = c("time_tfl_mid", 
                                                                                                               "pm25_a_mid"),
                                                                                   t_start = 0,
                                                                                   t_end = 26,
                                                                                   parallelise = FALSE,
                                                                                   censor_counts_threshold = 10,
                                                                                   aggregate_across_years = TRUE,
                                                                                   n_years_to_aggregate = 2,
                                                                                   exposure_scaling_factor = 0.5,
                                                                                   family = "binomial")
  ),
  
  tar_target(robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
             
             get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
                                                                                                                
                                                                                                                function(data){
                                                                                                                  data <- data %>% 
                                                                                                                    mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl_1991, n = 20)) %>%
                                                                                                                    filter(cumulative_pm25_tfl_b != 20)
                                                                                                                }),
                                                                                   time_var = time_at_cancer_censor,
                                                                                   event_var = cancer_at_censor,
                                                                                   treated_var = cumulative_pm25_tfl,
                                                                                   fixed_predictors = c("age", "sex", "ethnicity"),
                                                                                   time_varying_predictors = c("time_tfl_mid", 
                                                                                                               "pm25_a_mid"),
                                                                                   t_start = 0,
                                                                                   t_end = 24,
                                                                                   parallelise = FALSE,
                                                                                   censor_counts_threshold = 10,
                                                                                   aggregate_across_years = TRUE,
                                                                                   n_years_to_aggregate = 2,
                                                                                   exposure_scaling_factor = 0.5,
                                                                                   family = "binomial")
  ),
  
  ### Cox proportional hazards models ######################################################################################
  
  # Cox PH for all-cause mortality in cohort of 1991 tube commuters, continuous exposure data as covariate
  tar_target(model_cox_ph_static_mortality_tube_1991, fit_cox_model(data = data_underground_commuters_1991,
                                                     event_var = "dead_at_censor",
                                                     time_var = "time_at_death_censor",
                                                     exposure_vars = "cumulative_pm25_tfl",
                                                     covariates = c("sex", "ethnicity",
                                                                    "pm25_a_mid", "age", "time_tfl_mid"),
                                                     type = "right")),
  
  # Weighted Cox PH for all-cause mortality in cohort of 1991 tube and train commuters, binary tube exposure as covariate
  tar_target(model_cox_ph_static_mortality_tube_vs_train_1991, fit_cox_model(data = data_underground_train_commuters_1991,
                                                     event_var = "dead_at_censor",
                                                     time_var = "time_at_death_censor",
                                                     exposure_vars = "underground",
                                                     covariates = c("sex", 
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
                                                     type = "right")),
  
  # Export results from Cox PH models as table
  tar_target(tbl_results_cox_ph_models, get_tbl_results_cox_ph_models(model_cox_ph_static_mortality_tube_vs_train_1991,
                                                                      model_cox_ph_static_mortality_tube_1991) %>%
               
               gt() %>% 
               fmt_number(decimals = 2) %>% 
               cols_label(term = "Exposure variable", 
                          estimate = "Hazard ratio", 
                          conf.low = "95% CI lower bound", 
                          conf.high = "95% CI upper bound") %>% 
               tab_header("Estimated hazard ratios from Cox Proportional Hazards models - all-cause mortality") %>% 
               tab_footnote("The hazard ratio for the 'Underground commuter' exposure represents the hazard ratio for commuting 
                            via the underground relative to the train in the underground vs. train cohort. The hazard ratio for the 
                            'Cumulative commute PM2.5 exposure' represents the hazard ratio associated wth a one-unit increase in cumulative 
                            commute PM2.5 exposure. In the underground vs. train cohort, the model was adjusted for sex, ethnicity, tenure, 
                            distance to work, long-term illness, car_access, economic activity, social class, marital status, ambient PM2.5 
                            exposure, and age. In the underground cohort, the model was adjusted for sex, ethnicity, ambient PM2.5 exposure, 
                            travel time to work on Transport for London, and age.") %>%
               gtsave("For publication/Supplementary/Table_2.docx")),
  
  ######################################################################################################################
  ### Plot outputs from statistical modelling ##########################################################################
  ######################################################################################################################
  
  ### Plots for mortality outcomes #####################################################################################
  
  # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_mortality_tube_vs_train_1991,           
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_mortality_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Mortality, static")
  ),
  
  tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_1991, 
             
               make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991,
                                        time_var = t,
                                        survival_prob_var = survival_prob,
                                        survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                        id_var = id,
                                        exposure_var = underground,
                                        n_bootstrap_samples_to_plot = 100,
                                        n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Mortality, static")
  ),
  
  # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_g_formula_mortality_tube_vs_train_1991,
               
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Mortality, static")
  ),
  
  ### Plots of mortality survival curves for multi-wave exposures ------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave, 

               make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
                                        time_var = t,
                                        survival_prob_var = survival_prob,
                                        survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                        id_var = id,
                                        exposure_var = underground,
                                        n_bootstrap_samples_to_plot = 100,
                                        n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Mortality, sequential")
             ),
  
  tar_target(plot_survival_curve_mortality_tube_vs_train_multi_wave,
               
             make_plot_survival_curve(data = results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Mortality, sequential")
  ),
  
  ### Plots for plausible mortality outcomes #####################################################################################
  
  # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_plausible_mortality_tube_vs_train_1991,           
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible mortality, static")
  ),
  
  tar_target(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_1991, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible mortality, static")
  ),
  
  # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible mortality, static")
  ),
  
  ### Plots of mortality survival curves for multi-wave exposures ------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Plausible mortality, sequential")
  ),
  
  tar_target(plot_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible mortality, sequential")
  ),
  
  ### Plots for any cancer outcomes ###############################################################################################
  
  # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_cancer_tube_vs_train_1991,           
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Cancer, static")
  ),
  
  tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_1991, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Cancer, static")
  ),
  
  # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_g_formula_cancer_tube_vs_train_1991,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Cancer, static")
  ),
  
  ### Plots of cancer survival curves for multi-wave exposures ------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Cancer, sequential")
  ),
  
  tar_target(plot_survival_curve_cancer_tube_vs_train_multi_wave,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Cancer, sequential")
  ),
  
  ### Plots for plausible cancer outcomes -----------------------------------------------------------------------------------------
  
  # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_plausible_cancer_tube_vs_train_1991,           
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible cancer, static")
  ),
  
  tar_target(plot_survival_curve_ipw_plausible_cancer_tube_vs_train_1991, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Underground commuter") +
               ggtitle("Plausible cancer, static")
  ),
  
  # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
  tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Plausible cancer, static")
  ),
  
  ### Plots of plausible cancer survival curves for multi-wave exposures ------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Plausible cancer, sequential")
  ),
  
  tar_target(plot_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = underground,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Underground commuter") +
               ggtitle("Plausible cancer, sequential")
  ),
  
  ############################################################################################################################################
  ### PLOTS FOR CONTINUOUS EXPOSURE - G-FORMULA ##############################################################################################
  ############################################################################################################################################
  
  ### Static analysis ------------------------------------------------------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991, 

               make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
                                        time_var = t,
                                        survival_prob_var = survival_prob,
                                        survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                        id_var = id,
                                        exposure_var = cumulative_pm25_tfl,
                                        n_bootstrap_samples_to_plot = 100,
                                        n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Mortality, static")
             ),
  
  tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991, 
               
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 3) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Plausible mortality, static")
  ),
  
  tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Cancer, static")
  ),
  
  tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Plausible cancer, static")
  ),
  
  ### Sequential analysis -----------------------------------------------------------------------------------------------------------------------------------
  
  tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave, 

               make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
                                        time_var = t,
                                        survival_prob_var = survival_prob,
                                        survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                        id_var = id,
                                        exposure_var = cumulative_pm25_tfl,
                                        n_bootstrap_samples_to_plot = 100,
                                        n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Mortality, sequential")
  ),
  
  tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 3) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Plausible mortality, sequential")
  ),
  
  tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Cancer, sequential")
  ),
  
  tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave, 
             
             make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 5) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Plausible cancer, sequential")
  ),
  
  ### Robustness plots --------------------------------------------------------------------------------------------------------------------------------------
  
  tar_target(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_1991, 
             
             make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Mortality, static")
  ),
  
  tar_target(plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_1991, 
             
             make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Cancer, static")
  ),
  
  tar_target(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave, 
             
             make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "Survival\nprobability",
                    colour = "Exposure scenario") +
               ggtitle("Mortality, sequential")
  ),
  
  tar_target(plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave, 
             
             make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
                                      time_var = t,
                                      survival_prob_var = survival_prob,
                                      survival_prob_difference_final_period_var = survival_prob_difference_final_period,
                                      id_var = id,
                                      exposure_var = cumulative_pm25_tfl,
                                      n_bootstrap_samples_to_plot = 100,
                                      n_years_to_aggregate = 2) +
               labs(x = "Years since 1991",
                    y = "",
                    colour = "Exposure scenario") +
               ggtitle("Cancer, sequential")
  ),
  
  ### Miscellaneous plots -----------------------------------------------------------------------------------------------------------------------------------
  
  # Summary plot of exposure data
  tar_target(patchwork_summary_tfl_exposure_tube_cohort, make_patchwork_plot(list = list(plot_bins_avg_pm25_tube_cohort_1991,
                                                                                         plot_bins_time_tfl_tube_cohort_1991,
                                                                                         plot_bins_cumulative_pm25_tube_cohort_1991),
                                                                             title = "Summary of binned Transport for London air pollution exposures and travel times",
                                                                             ncol = 1) %>%
               
               ggsave("For publication/Main/Figure_1.png", ., width = 8, height = 8),
             format= "file"
             ),
  
  # Error bar plot for point estimates of final period risk differences under alternative IPW procedure
  tar_target(plot_survival_prob_difference_final_period_alternate_ipw, robustness_survival_prob_difference_final_period_alternate_ipw %>%
               
               mutate(loo_covariate = factor(loo_covariate, 
                                             levels = c("none", "age", "car_access", "distance_to_work", "econ_activity", "ethnicity", "long_term_illness",
                                                                       "marital_status", "pm25_a_mid", "sex", "social_class", "tenure"),
                                             labels = c("None", "Age", "Car access", "Distance to work", "Economic activity", "Ethnicity", "Long-term illness",
                                                        "Marital status", "Ambient PM2.5 exposure", "Sex", "Social class", "Tenure"))) %>%
               
               ggplot() +
               
               geom_point(aes(x = loo_covariate, y = survival_prob_difference_point_estimate * 100)) +
               
               geom_errorbar(aes(x = loo_covariate, ymin = ci_lower_bound * 100, ymax = ci_upper_bound * 100)) +
               
               ylim(-5, 5) +
               
               geom_hline(yintercept = 0, linetype = "dashed") +
               
               coord_flip() +
               
               plot_opts +
               
               ggtitle("Leave-one-out covariate") +
               
               labs(x = "",
                    y = "Final period survival\nprobability difference (%)") 
             ),
  
  ###########################################################################################################################################################
  ### COMBINE PLOTS USING PATCHWORK #########################################################################################################################
  ###########################################################################################################################################################
  
  tar_target(patchwork_survival_curves_ipw_main_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_ipw_mortality_tube_vs_train_1991,
                                                                                               plot_survival_curve_ipw_cancer_tube_vs_train_1991,
                                                                                               plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
                                                                                               plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave),
                                                                                         title = "Weighted survival curves for mortality and cancer - underground vs. train cohort",
                                                                                                legend_position = "bottom",
                                                                                                ncol = 2,
                                                                                         guides = "collect") %>%
               
               ggsave("For publication/Main/Figure_2.png", ., height = 8, width = 8, create.dir = TRUE),
             format = "file"
  ),
  
  tar_target(patchwork_survival_curves_ipw_supplementary_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
                                                                                               plot_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
                                                                                               plot_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
                                                                                               plot_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave),
                                                                                   title = "Weighted survival curves for plausible mortality and cancer - underground vs. train cohort",
                                                                                   legend_position = "bottom",
                                                                                   ncol = 2,
                                                                                   guides = "collect") %>%
               
               ggsave("For publication/Supplementary/Figure_1.png", ., height = 8, width = 8, create.dir = TRUE),
             format = "file"
  ),
  
  tar_target(patchwork_survival_curves_unweighted_main_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_mortality_tube_vs_train_1991,
                                                                                               plot_survival_curve_cancer_tube_vs_train_1991,
                                                                                               plot_survival_curve_mortality_tube_vs_train_multi_wave,
                                                                                               plot_survival_curve_cancer_tube_vs_train_multi_wave),
                                                                                   title = "Unweighted survival curves for mortality and cancer - underground vs. train cohort",
                                                                                   legend_position = "bottom",
                                                                                   ncol = 2,
                                                                                   guides = "collect") %>%
               
               ggsave("For publication/Supplementary/Figure_2.png", ., height = 8, width = 8, create.dir = TRUE),
             format = "file"
  ),
  
  tar_target(patchwork_survival_curves_g_formula_static_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_g_formula_mortality_tube_vs_train_1991,
                                                                                                            plot_survival_curve_g_formula_cancer_tube_vs_train_1991,
                                                                                                       plot_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
                                                                                                       plot_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991),
                                                                                                   title = "G-formula survival curves for mortality and cancer - underground vs. train cohort",
                                                                                         legend_position = "bottom",
                                                                                         ncol = 2,
                                                                                         guides = "collect") %>%
               
               ggsave("For publication/Supplementary/Figure_3.png", ., height = 8, width = 8, create.dir = TRUE),
             format = "file"
  ),
  
  tar_target(
    patchwork_survival_curves_g_formula_main_tube_continuous_exposure, make_patchwork_plot(list = list(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
                                                                                                              plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
                                                                                                       plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
                                                                                                       plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave),
                                                                                                     legend_position = "bottom",
                                                                                                     title = "G-formula survival curves for mortality and cancer - underground cohort",
                                                                                                     ncol = 2,
                                                                                                     guides = "collect") %>%
      
      ggsave("For publication/Main/Figure_3.png", ., height = 8, width = 8, create.dir = TRUE),
    format = "file"
  ),
  
  tar_target(
    patchwork_survival_curves_g_formula_supplementary_tube_continuous_exposure, make_patchwork_plot(list = list(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
                                                                                                       plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave),
                                                                                           legend_position = "bottom",
                                                                                           title = "G-formula survival curves for plausible mortality - underground cohort",
                                                                                           ncol = 2,
                                                                                           guides = "collect") %>%
      
      ggsave("For publication/Supplementary/Figure_4.png", ., height = 8, width = 8, create.dir = TRUE),
    format = "file"
  ),
  
  tar_target(
    patchwork_survival_curves_g_formula_robustness_tube_continuous_exposure, make_patchwork_plot(list = list(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
                                                                                                       plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
                                                                                                       plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
                                                                                                       plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave),
                                                                                           legend_position = "bottom",
                                                                                           title = "G-formula survival curves for mortality and cancer - underground cohort, high exposures removed",
                                                                                           ncol = 2,
                                                                                           guides = "collect") %>%
      
      ggsave("For publication/Supplementary/Figure_5.png", ., height = 8, width = 8, create.dir = TRUE),
    format = "file"
  ),
  
  tar_target(patchwork_ipw_robustness, make_patchwork_plot(list = list(love_plot_data_underground_train_commuters_1991_ipw,
                                                                       plot_survival_prob_difference_final_period_alternate_ipw),
                                                           title = "Inverse probability weighting - 1991 covariate balance and leave-one-out sensitivity analysis",
                                                           ncol = 2,
                                                           legend_position = "bottom") %>%
               
               ggsave("For publication/Main/Figure_4.png", ., height = 8, width = 8),
             format= "file")
)