### Script name: _targets.R
### Author: CK
### Last edit: 27-05-2025

# Description ------------------------------------------------------------------

# Main targets script to define analysis pipeline for ONS-LS tube study
# Different sections of the analysis are stored under different headings
# All file paths have been removed

################################################################################
### SETUP ######################################################################
################################################################################

# Load necessary packages to run pipeline

source("R/install_packages.R")

load_packages(install_location = "*",
              repo_location = "*",
              package_list = c("here", "xfun", "janitor", "dplyr", "tibble", "ggplot2", 
                               "ggpubr", "ggExtra", "stargazer","targets", "tarchetypes", "usethis",
                               "stringr", "labelled", "gt", "gtsummary", "rlang",
                               "viridis", "survival", "survminer", "visNetwork",
                               "haven", "caret", "class", "rpart", "ranger", "tidylog",
                               "conflicted", "doParallel", "patchwork", "boot", "glmnet", "cobalt",
                               "forcats", "tidyr", "car", "tidymodels", "broom.helpers", "survey", "cardx",
                               "RhpcBLASctl", "profvis", "speedglm", "lmtp", "checkmate", "nnls", "SuperLearner",
                               "lifecycle", "isotone", "ife"))

library(here)
library(targets)
library(tarchetypes)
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
                            "forcats", "tidyr", "splines", "car", "furrr", "tidymodels", "foreach", "survey", "cardx",
                            "RhpcBLASctl", "lmtp", "SuperLearner", "ranger"),
               garbage_collection = TRUE,
               storage = "worker",
               retrieval = "worker",
               seed = 42)

source("functions.R")
source("R/load_env.R")

# Set up multisession parallel processing - need to invoke number of workers in `tar_make_future! Use 'availableCores()-1`
future::plan(multisession, workers = parallelly::availableCores() - 1, rscript_libs = "*")
options(future.globals.maxSize = 2 * 1024^3, future.stdout = TRUE, future.stderr = TRUE)

# Prefer tidylog and dplyr
conflicted::conflict_prefer_all("dplyr", c("tidylog", "gtsummary", "stats", "tidyr"))
conflicted::conflicts_prefer(dplyr::lag)

# Define main pipeline ---------------------------------------------------------

list(
  
#####################################################################################################
### LOAD AND CLEAN DATA #############################################################################
#####################################################################################################
  
# Get file paths
  tar_target(path_data_ons_ls_raw, here("*"),
             format = "file"), 
  
  tar_target(path_data_pm25_origin_destination_1991_raw, here("*"),
             format = "file"),
  
  tar_target(path_data_pm25_origin_destination_2001_raw, here("*"),
             format = "file"),
  
  tar_target(path_data_pm25_origin_destination_2011_raw, here("*"),
             format = "file"),
  
  tar_target(path_data_pm25_a_bins, here("*"),
             format = "file"),
  
  tar_target(path_data_pm25_tfl_bins, here("*"),
             format = "file"),
  
  tar_target(path_data_time_tfl_bins, here("*"),
             format = "file"),

  tar_target(path_data_imd_1991, here("*"),
             format = "file"),

  tar_target(path_data_imd_2001, here("*"),
           format = "file"),

  tar_target(path_data_imd_2011, here("*"),
           format = "file"),

# Load and clean raw ONS-LS data
  
  tar_target(data_ons_ls_raw, read_dta(path_data_ons_ls_raw) %>%
                  as_tibble()),
  
  tar_target(data_ons_ls_cleaned, clean_data_ons_ls(data_ons_ls_raw),
             deployment = "main"),
  
  # Merge exposure data and IMD data

tar_target(data_imd_1991, read_dta(path_data_imd_1991) %>%
             dplyr::mutate(imd_quintile_1991 = as.factor(case_when(between(imd_rank20, 1, 4) ~ 1,
                                                         between(imd_rank20, 5, 8) ~ 2,
                                                         between(imd_rank20, 9, 12) ~ 3,
                                                         between(imd_rank20, 13, 16) ~ 4,
                                                         between(imd_rank20, 17, 20) ~ 5,
                                                         .default = NA))) %>%
             dplyr::select(-imd_rank20)),

tar_target(data_imd_2001, read_dta(path_data_imd_2001) %>%
             dplyr::mutate(imd_quintile_2001 = as.factor(case_when(between(imd_rank20, 1, 4) ~ 1,
                                                                   between(imd_rank20, 5, 8) ~ 2,
                                                                   between(imd_rank20, 9, 12) ~ 3,
                                                                   between(imd_rank20, 13, 16) ~ 4,
                                                                   between(imd_rank20, 17, 20) ~ 5,
                                                                   .default = NA))) %>%
             dplyr::select(-imd_rank20)),

tar_target(data_imd_2011, read_dta(path_data_imd_2011) %>%
             dplyr::mutate(imd_quintile_2011 = as.factor(case_when(between(imd_rank20, 1, 4) ~ 1,
                                                                   between(imd_rank20, 5, 8) ~ 2,
                                                                   between(imd_rank20, 9, 12) ~ 3,
                                                                   between(imd_rank20, 13, 16) ~ 4,
                                                                   between(imd_rank20, 17, 20) ~ 5,
                                                                   .default = NA))) %>%
             dplyr::select(-imd_rank20)),

  tar_target(data_ons_ls_cleaned_pm25, merge_data_ons_pm25_exposure(path_data_pm25_origin_destination_1991_raw = path_data_pm25_origin_destination_1991_raw,
                                                                    path_data_pm25_origin_destination_2001_raw = path_data_pm25_origin_destination_2001_raw,
                                                                    path_data_pm25_origin_destination_2011_raw = path_data_pm25_origin_destination_2011_raw,
                                                                    path_data_pm25_a_bins = path_data_pm25_a_bins,
                                                                    path_data_pm25_tfl_bins = path_data_pm25_tfl_bins,
                                                                    path_data_time_tfl_bins = path_data_time_tfl_bins,
                                                                    pm25_a_var = "pm25_a_b",
                                                                    pm25_tfl_var = "pm25_tfl_b",
                                                                    time_tfl_var = "time_tfl_b",
                                                                    data_ons_ls_cleaned = data_ons_ls_cleaned) %>%
               
               left_join(data_imd_1991, by = "coreno") %>%
               left_join(data_imd_2001, by = "coreno") %>%
               left_join(data_imd_2011, by = "coreno"),
             deployment = "main"),
  
  tar_target(data_ons_ls_cleaned_pm25_long, pivot_longer(data_ons_ls_cleaned_pm25,
                                                       ends_with(c("1991", "2001", "2011")), 
                                                       names_to = c(".value", "census_wave"), 
                                                       names_pattern = "(.*)_(.*)") %>%
               
               # Create time intervals based on individual age at end of Census year to allow time-varying covariates.
               # If between 1991-2001 or 2001-2011, end of interval = start of interval + 9, if after 2011 then
               # end of interval = age at censor (i.e. when the individual stopped being observed)
               dplyr::mutate(census_wave = as.numeric(census_wave),
                      interval_start = census_wave - year_of_birth,
                      interval_end = if_else(census_wave %in% c(1991, 2001), interval_start + 9, age_at_censor)) %>%
               
               # If imputed age at start of interval is larger than age of censoring, remove row
               dplyr::filter(age_at_censor >= interval_start) %>%
               
               # If interval_end = interval_start (i.e. died in same year as observed in Census, add 1 to interval_end (to avoid NAs))
               dplyr::mutate(interval_end = if_else(interval_end == interval_start, interval_end + 1, interval_end))),
  
  ###################################################################################################################################
  ### MAKE DATA SUBSETS READY FOR ANALYSIS ##########################################################################################
  ###################################################################################################################################
  
  # In this section, we generate two cohorts with different sources of exposure variation. In the first, we use estimated PM2.5 exposure
  # and in the second we use a binary indicator for commute mode
  
  # Make cohort of 1991 tube/train commuters for continuous exposure analysis
  tar_target(data_underground_train_commuters_1991_continuous_exposure, data_ons_ls_cleaned_pm25_long %>%
               
               dplyr::filter(in_census == 1) %>%
               
               # Generate column capturing the last census wave the respondent is observed at
               # (used to define censoring mechanism later)
               dplyr::mutate(last_census = max(census_wave, na.rm = TRUE),
                             .by = coreno) %>%
               
               # Filter 1991 census
               dplyr::filter(census_wave == 1991, 
                             !is.na(cumulative_pm25_tfl),
                             transit %in% c("Underground",
                                            "Train")) %>%
               
               # Select outcome data and covariates
               dplyr::select(coreno, year_of_death, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      age_at_censor, sex, age, cancer_at_censor, year_of_first_cancer,
                      plausible_cancer_at_censor, year_of_first_plausible_cancer, ethnicity:occupation_major_group, 
                      social_class, marital_status, pm25_a_mid, time_tfl_mid, pm25_tfl_mid, cumulative_pm25_tfl,
                      qual_coefvar, qual_timetube, qual_timewalk, imd_quintile, last_census) %>%
               
               # Filter observations with missing covariates
               dplyr::filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status, imd_quintile),
                        ~ !is.na(.))
               ) %>%
               
               # Get rid of unused factors
               dplyr::mutate(across(where(is.factor), fct_drop)) %>%
               
               # Filter rows with distance to work == "Other" and where econ activity is 'inactive (very few observations)
               dplyr::filter(distance_to_work != "Other",
                             econ_activity != "Inactive") %>%
               
               # Generate 'time_at_death_censor',  'time_at_cancer_censor', and 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               # Note add 1 so should be interpreted as 'the period where the event first occurred'
               # We define the censoring year as the last census year observed whenever an individual missed a subsequent census
               # For individuals who completed the 2011 Census, we set censoring year to 2021
               dplyr::mutate(time_at_death_censor = case_when(is.na(year_of_death) & last_census == 2011 ~ max(year_of_death, na.rm = TRUE) - 1991 + 1,
                                                              is.na(year_of_death) & last_census < 2011 ~ last_census - 1991 + 1,
                                                              !is.na(year_of_death) ~ year_of_death - 1991 + 1),
                             
                             time_at_cancer_censor = case_when(is.na(year_of_first_cancer) & last_census == 2011 ~ pmin(max(year_of_first_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                              is.na(year_of_first_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                              !is.na(year_of_first_cancer) ~ year_of_first_cancer - 1991 + 1),
                      
                      time_at_plausible_cancer_censor = case_when(is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ pmin(max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                                  is.na(year_of_first_plausible_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                                  !is.na(year_of_first_plausible_cancer) ~ year_of_first_plausible_cancer - 1991 + 1)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               dplyr::mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 1, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 1, NA, time_at_plausible_cancer_censor)) %>%
               
               # Reset time at death censor variable to the time at first cancer variable if time_at_cancer_censor > time_at_death_censor
               dplyr::mutate(time_at_death_censor = if_else(!is.na(time_at_cancer_censor) & time_at_cancer_censor > time_at_death_censor, time_at_cancer_censor, time_at_death_censor))
             ),
  
  # Make dataset of active commuters either using tube or train in 1991 (note here we filter 
  # only train commuters with available ambient PM2.5 exposure data, as this implies
  # that these commuters were living in the Greater London area and had at least some probability of commuting by tube in 1991, satisfying
  # structural positivity
  tar_target(data_underground_train_commuters_1991,
             
             data_ons_ls_cleaned_pm25_long %>%
               
               dplyr::filter(in_census == 1) %>%
               
               # Generate column capturing the last census wave the respondent is observed at
               # (used to define censoring mechanism later)
               dplyr::mutate(last_census = max(census_wave, na.rm = TRUE),
                             .by = coreno) %>%
               
               dplyr::filter(census_wave == 1991,
                             transit %in% c("Underground",
                                            "Train")) %>%
               
               # Select outcome data and covariates
               dplyr::select(coreno, year_of_death, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      transit, age_at_censor, sex, age, cancer_at_censor, year_of_first_cancer,
                      plausible_cancer_at_censor, year_of_first_plausible_cancer, ethnicity:occupation_major_group, social_class, 
                      marital_status, pm25_a_mid, time_tfl_mid, pm25_tfl_mid, cumulative_pm25_tfl, qual_coefvar, qual_timetube, qual_timewalk, imd_quintile, last_census, in_london) %>%
               
               # Filter observations with missing covariates (note we don't need to remove missing `time_tfl_mid` and `pm25_tfl_mid` as we don't use them in calculations)
               dplyr::filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status, pm25_a_mid, imd_quintile),
                        ~ !is.na(.))
               ) %>%
               
               # Get rid of unused factors
               dplyr::mutate(across(where(is.factor), fct_drop)) %>%
               
               # Filter rows with distance to work == "Other" (very few observations)
               dplyr::filter(distance_to_work != "Other",
                             econ_activity != "Inactive") %>%
               
               # Generate exposure variable called "underground" equal to 1 if the
               # individual used the underground and 0 if not
               dplyr::mutate(underground = if_else(
                   transit == "Underground", 1, 0)
                 ) %>%
               
               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables 
               # centred on 1991 - equal to censoring year if individual did not die/get cancer 
               # and the year of death/year of first cancer if they did die/get cancer
               dplyr::mutate(time_at_death_censor = case_when(is.na(year_of_death) & last_census == 2011 ~ max(year_of_death, na.rm = TRUE) - 1991 + 1,
                                                              is.na(year_of_death) & last_census < 2011 ~ last_census - 1991 + 1,
                                                              !is.na(year_of_death) ~ year_of_death - 1991 + 1),
                             
                             time_at_cancer_censor = case_when(is.na(year_of_first_cancer) & last_census == 2011 ~ pmin(max(year_of_first_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                               is.na(year_of_first_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                               !is.na(year_of_first_cancer) ~ year_of_first_cancer - 1991 + 1),
                             
                             time_at_plausible_cancer_censor = case_when(is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ pmin(max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                                         is.na(year_of_first_plausible_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) ~ year_of_first_plausible_cancer - 1991 + 1)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these 
               # individuals from the analysis
               dplyr::mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 1, NA, time_at_cancer_censor),
                      time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 1, NA, time_at_plausible_cancer_censor)) %>%
               
               # Reset time at death censor variable to the time at first cancer variable if time_at_cancer_censor > time_at_death_censor
               dplyr::mutate(time_at_death_censor = if_else(!is.na(time_at_cancer_censor) & time_at_cancer_censor > time_at_death_censor, time_at_cancer_censor, time_at_death_censor)) 
  ),
  
  # Generate multi-wave cohort of underground commuters in 1991
  tar_target(data_underground_train_commuters_multi_wave_continuous_exposure,

             data_ons_ls_cleaned_pm25 %>%

               dplyr::filter(in_census_1991 == 1,
                             transit_1991 %in% c("Underground",
                                                 "Train")) %>%
               
               # Search for missing covariates across census waves
               dplyr::mutate(missing_covars_2001 = if_else(if_any(c(sex_2001, ethnicity_2001, tenure_2001, distance_to_work_2001, 
                                                                    long_term_illness_2001, car_access_2001, econ_activity_2001, 
                                                                    social_class_2001, marital_status_2001, age_2001, imd_quintile_2001), is.na), 1, 0),
                             missing_covars_2011 = if_else(if_any(c(sex_2011, ethnicity_2011, tenure_2011, distance_to_work_2011, 
                                                                    long_term_illness_2011, car_access_2011, econ_activity_2011, 
                                                                    social_class_2011, marital_status_2011, age_2011, imd_quintile_2011), is.na), 1, 0)) %>%
  
  # Create 'missing treatment' indicator
  dplyr::mutate(missing_treat_2001 = if_else((transit_2001 %in% c("Underground", "Train") & is.na(cumulative_pm25_tfl_2001)) | (in_census_2001 %in% 1 & is.na(transit_2001)), 1, 0),
                missing_treat_2011 = if_else((transit_2011 %in% c("Underground", "Train") & is.na(cumulative_pm25_tfl_2011)) | (in_census_2011 %in% 1 & is.na(transit_2011)), 1, 0)) %>%
  
  # Generate column capturing the last census wave the respondent is observed at
  # (used to define censoring mechanism later). Here we censor people if they have missing values for the covariates in a Census wave and if they deviate from protocol
  dplyr::mutate(last_census = case_when(in_census_2001 == 0 ~ 1991,
                                        in_census_2001 == 1 & (missing_covars_2001 == 1 | missing_treat_2001) ~ 1991,
                                        in_census_2001 == 1 & missing_covars_2001 == 0 & missing_treat_2001 == 0 & in_census_2011 == 0 ~ 2001,
                                        in_census_2001 == 1 & missing_covars_2001 == 0 & missing_treat_2001 == 0 & in_census_2011 == 1 & (missing_covars_2011 == 1 | missing_treat_2011 == 1) ~ 2001,
                                        in_census_2001 == 1 & missing_covars_2001 == 0 & missing_treat_2001 == 0 & in_census_2011 == 1 & missing_covars_2011 == 0 & missing_treat_2011 == 0 ~ 2011),
                .by = coreno) %>%

               # Select outcome, treatment variables and covariates
               dplyr::select(coreno, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      cancer_at_censor, plausible_cancer_at_censor, last_census,
                      year_of_death, year_of_first_cancer, year_of_first_plausible_cancer, starts_with("transit"), starts_with("in_census"), starts_with("last_census"), starts_with("in_london"),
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
                                                                        "pm25_tfl_mid",
                                                                        "time_tfl_mid",
                                                                        "age",
                                                                        "qual",
                                                                        "imd_quintile"))) %>%

               # Filter NA values in 1991 covariates
               dplyr::filter(if_all(ends_with("1991"), ~ !is.na(.))) %>%

               # Filter rows with very few observations (problem for cross-fitting)
               dplyr::filter(distance_to_work_1991 != "Other", econ_activity_1991 != "Inactive",
                             (is.na(econ_activity_2001) | econ_activity_2001 != "Student"),
                             (is.na(econ_activity_2011) | econ_activity_2011 != "Student"),
                             (is.na(distance_to_work_2001) | distance_to_work_2001 != "Other")) %>%

               # Create 3-period setup for censoring and event variables
               dplyr::mutate(period_of_death = case_when(between(year_of_death, 1991, 2000) ~ 1,
                                                         between(year_of_death, 2001, 2010) ~ 2,
                                                         year_of_death >= 2011 ~ 3),
                             period_of_first_cancer = case_when(between(year_of_first_cancer, 1991, 2000) ~ 1,
                                                                between(year_of_first_cancer, 2001, 2010) ~ 2,
                                                                year_of_first_cancer >= 2011 ~ 3,
                                                                year_of_first_cancer < 1991 ~ 0),
                             period_of_first_plausible_cancer = case_when(between(year_of_first_plausible_cancer, 1991, 2000) ~ 1,
                                                                          between(year_of_first_plausible_cancer, 2001, 2010) ~ 2,
                                                                          year_of_first_plausible_cancer >= 2011 ~ 3,
                                                                          year_of_first_plausible_cancer < 1991 ~ 0),
                             last_census_period = case_when(last_census == 1991 ~ 1,
                                                            last_census == 2001 ~ 2,
                                                            last_census == 2011 ~ 3)) %>%
               
               # Create new dead_at_censor / cancer_at_censor / plausible_cancer_at_censor variables equal to 1
               # if had the event before or during the censoring period
               mutate(dead_at_censor = if_else(!is.na(period_of_death) & period_of_death <= last_census_period, 1, 0),
                      plausible_dead_at_censor = dead_at_censor * plausible_dead_at_censor, # plausible dead only if dead + plausible cause
                      implausible_dead_at_censor = dead_at_censor * implausible_dead_at_censor,
                      respiratory_dead_at_censor = dead_at_censor * respiratory_dead_at_censor,
                      cardio_dead_at_censor = dead_at_censor * cardio_dead_at_censor,
                      neuro_dead_at_censor = dead_at_censor * neuro_dead_at_censor,
                      cancer_at_censor = if_else(!is.na(period_of_first_cancer) & period_of_first_cancer <= last_census_period, 1, 0),
                      plausible_cancer_at_censor = if_else(!is.na(period_of_first_plausible_cancer) & period_of_first_plausible_cancer <= last_census_period, 1, 0)) %>%
               
               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables
               # centred on 1991 - equal to censoring year if individual did not die/get cancer
               # and the year of death/year of first cancer if they did die/get cancer
               dplyr::mutate(time_at_death_censor = case_when(is.na(year_of_death) & last_census == 2011 ~ max(year_of_death, na.rm = TRUE) - 1991 + 1,
                                                              is.na(year_of_death) & last_census < 2011 ~ last_census - 1991 + 1,
                                                              !is.na(year_of_death) & last_census == 2011 ~ year_of_death - 1991 + 1,
                                                              !is.na(year_of_death) & last_census < 2011 & year_of_death - last_census < 10 ~ year_of_death - 1991 + 1,
                                                              !is.na(year_of_death) & last_census < 2011 & year_of_death - last_census >= 10 ~ last_census - 1991 + 1),
                             
                             time_at_cancer_censor = case_when(is.na(year_of_first_cancer) & last_census == 2011 ~ pmin(max(year_of_first_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                               is.na(year_of_first_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census == 2011 ~ year_of_first_cancer - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census < 2011 & year_of_first_cancer - last_census < 10 ~ year_of_first_cancer - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census < 2011 & year_of_first_cancer - last_census >= 10 ~ last_census - 1991 + 1),
                             
                             time_at_plausible_cancer_censor = case_when(is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ pmin(max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                                         is.na(year_of_first_plausible_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ year_of_first_plausible_cancer - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census < 2011 & year_of_first_plausible_cancer - last_census < 10 ~ year_of_first_plausible_cancer - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census < 2011 & year_of_first_plausible_cancer - last_census >= 10 ~ last_census - 1991 + 1)) %>%
               
               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these
               # individuals from the analysis
               dplyr::mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 1, NA, time_at_cancer_censor),
                             time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 1, NA, time_at_plausible_cancer_censor)) %>%
               
               # Create time-varying indicator for commuting on underground or train in each Census wave 
               dplyr::mutate(underground_train_commuter_1991 = 1,
                             underground_train_commuter_2001 = if_else(transit_2001 %in% c("Underground", "Train"), 1, 0),
                             underground_train_commuter_2011 = if_else(transit_2011 %in% c("Underground", "Train"), 1, 0)) %>%
               
               # Edit cumulative exposure variable such that it is set to 0 if commute mode is not underground
               dplyr::mutate(cumulative_pm25_tfl_2001 = if_else(underground_train_commuter_2001 == 1, cumulative_pm25_tfl_2001, 0),
                             cumulative_pm25_tfl_2011 = if_else(underground_train_commuter_2011 == 1, cumulative_pm25_tfl_2011, 0)) %>%
               
               # Remove observations with social_class = "Armed forces" due to very few observations
               dplyr::filter((social_class_2001 != "Armed forces" | is.na(social_class_2001)) & (social_class_2011 != "Armed forces" | is.na(social_class_2011))) %>%
    
               # Remove observations with econ_activity = "Student" due to few observations
               dplyr::filter(econ_activity_2001 != "Student" | is.na(econ_activity_2001)) %>%
               
               reshape_decadal() 
    
  ),

  # Generate multi-wave cohort of underground and train commuters in 1991
  tar_target(data_underground_train_commuters_multi_wave,

             data_ons_ls_cleaned_pm25 %>%

               dplyr::filter(in_census_1991 == 1,
                             transit_1991 %in% c("Underground",
                                                 "Train")) %>%
               
               # Search for missing covariates across census waves
               dplyr::mutate(missing_covars_2001 = if_else(if_any(c(sex_2001, ethnicity_2001, tenure_2001, distance_to_work_2001, 
                                                             long_term_illness_2001, car_access_2001, econ_activity_2001, transit_2001,
                                                             social_class_2001, marital_status_2001, age_2001, imd_quintile_2001), is.na), 1, 0),
                             missing_covars_2011 = if_else(if_any(c(sex_2011, ethnicity_2011, tenure_2011, distance_to_work_2011, 
                                                                    long_term_illness_2011, car_access_2011, econ_activity_2011, transit_2011,
                                                                    social_class_2011, marital_status_2011, age_2011, imd_quintile_2011), is.na), 1, 0)) %>%

               # Generate column capturing the last census wave the respondent is observed at
               # (used to define censoring mechanism later). Here we censor people if they have missing values for the covariates in a Census wave and if they deviate from protocol
               dplyr::mutate(last_census = case_when(in_census_2001 == 0 ~ 1991,
                                                     in_census_2001 == 1 & missing_covars_2001 == 1 ~ 1991,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 0 ~ 2001,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 1 & missing_covars_2011 == 1 ~ 2001,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 1 & missing_covars_2011 == 0 ~ 2011),
                             .by = coreno) %>%
               
               # Select outcome, treatment variables and covariates
               dplyr::select(coreno, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      cancer_at_censor, plausible_cancer_at_censor, last_census,
                      year_of_death, year_of_first_cancer, year_of_first_plausible_cancer, starts_with("transit"), starts_with("in_census"), starts_with("in_london"),
                      starts_with(c("sex",
                                                                        "ethnicity",
                                                                        "tenure",
                                                                        "distance_to_work",
                                                                        "long_term_illness",
                                                                        "car_access",
                                                                        "econ_activity",
                                                                        "social_class",
                                                                        "marital_status",
                                                                        "pm25_a_mid",
                                                                        "age",
                                                                        "qual",
                                    "imd_quintile"))) %>%

               # Filter NA values in 1991 covariates (use pm25_a_mid_1991 to select people living in London but then don't include in confounders), 2001 covariates if final Census year is 2001, and 2011 covariates if final Census year is 2011
               dplyr::filter(if_all(c(sex_1991, ethnicity_1991, tenure_1991, distance_to_work_1991, 
                                      long_term_illness_1991, car_access_1991, econ_activity_1991, 
                                      social_class_1991, marital_status_1991, pm25_a_mid_1991, age_1991), ~ !is.na(.))) %>%

               # Filter rows with distance to work == "Other" (very few observations)
               dplyr::filter(distance_to_work_1991 != "Other" &
                               econ_activity_1991 != "Inactive") %>%
               
               # Create 3-period setup for censoring and event variables
               dplyr::mutate(period_of_death = case_when(between(year_of_death, 1991, 2000) ~ 1,
                                                         between(year_of_death, 2001, 2010) ~ 2,
                                                         year_of_death >= 2011 ~ 3),
                             period_of_first_cancer = case_when(between(year_of_first_cancer, 1991, 2000) ~ 1,
                                                         between(year_of_first_cancer, 2001, 2010) ~ 2,
                                                         year_of_first_cancer >= 2011 ~ 3,
                                                         year_of_first_cancer < 1991 ~ 0),
                             period_of_first_plausible_cancer = case_when(between(year_of_first_plausible_cancer, 1991, 2000) ~ 1,
                                                                between(year_of_first_plausible_cancer, 2001, 2010) ~ 2,
                                                                year_of_first_plausible_cancer >= 2011 ~ 3,
                                                                year_of_first_plausible_cancer < 1991 ~ 0),
                             last_census_period = case_when(last_census == 1991 ~ 1,
                                                            last_census == 2001 ~ 2,
                                                            last_census == 2011 ~ 3)) %>%
               
               # Create new dead_at_censor / cancer_at_censor / plausible_cancer_at_censor variables equal to 1
               # if had the event before or during the censoring period
               mutate(dead_at_censor = if_else(!is.na(period_of_death) & period_of_death <= last_census_period, 1, 0),
                      plausible_dead_at_censor = dead_at_censor * plausible_dead_at_censor, # plausible dead only if dead + plausible cause
                      implausible_dead_at_censor = dead_at_censor * implausible_dead_at_censor,
                      respiratory_dead_at_censor = dead_at_censor * respiratory_dead_at_censor,
                      cardio_dead_at_censor = dead_at_censor * cardio_dead_at_censor,
                      neuro_dead_at_censor = dead_at_censor * neuro_dead_at_censor,
                      cancer_at_censor = if_else(!is.na(period_of_first_cancer) & period_of_first_cancer <= last_census_period, 1, 0),
                      plausible_cancer_at_censor = if_else(!is.na(period_of_first_plausible_cancer) & period_of_first_plausible_cancer <= last_census_period, 1, 0)) %>%

               # Generate 'time_at_death_censor', 'time_at_cancer_censor', 'time_at_plausible_cancer_censor' variables
               # centred on 1991 - equal to censoring year if individual did not die/get cancer
               # and the year of death/year of first cancer if they did die/get cancer
               dplyr::mutate(time_at_death_censor = case_when(is.na(year_of_death) & last_census == 2011 ~ max(year_of_death, na.rm = TRUE) - 1991 + 1,
                                                              is.na(year_of_death) & last_census < 2011 ~ last_census - 1991 + 1,
                                                              !is.na(year_of_death) & last_census == 2011 ~ year_of_death - 1991 + 1,
                                                              !is.na(year_of_death) & last_census < 2011 & year_of_death - last_census < 10 ~ year_of_death - 1991 + 1,
                                                              !is.na(year_of_death) & last_census < 2011 & year_of_death - last_census >= 10 ~ last_census - 1991 + 1),
                             
                             time_at_cancer_censor = case_when(is.na(year_of_first_cancer) & last_census == 2011 ~ pmin(max(year_of_first_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                               is.na(year_of_first_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census == 2011 ~ year_of_first_cancer - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census < 2011 & year_of_first_cancer - last_census < 10 ~ year_of_first_cancer - 1991 + 1,
                                                               !is.na(year_of_first_cancer) & last_census < 2011 & year_of_first_cancer - last_census >= 10 ~ last_census - 1991 + 1),
                             
                             time_at_plausible_cancer_censor = case_when(is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ pmin(max(year_of_first_plausible_cancer, na.rm = TRUE) - 1991 + 1, time_at_death_censor),
                                                                         is.na(year_of_first_plausible_cancer) & last_census < 2011 ~ last_census - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census == 2011 ~ year_of_first_plausible_cancer - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census < 2011 & year_of_first_plausible_cancer - last_census < 10 ~ year_of_first_plausible_cancer - 1991 + 1,
                                                                         !is.na(year_of_first_plausible_cancer) & last_census < 2011 & year_of_first_plausible_cancer - last_census >= 10 ~ last_census - 1991 + 1)) %>%

               # Sometimes, individuals could have had cancer pre-1991, in which
               # case they are classified as having the event before follow-up. In this
               # case, set time_at_cancer_censor to NA so as to remove these
               # individuals from the analysis
               dplyr::mutate(time_at_cancer_censor = if_else(time_at_cancer_censor < 1, NA, time_at_cancer_censor),
                             time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor < 1, NA, time_at_plausible_cancer_censor)) %>%
               
               # Create time-varying indicator for treatment - equal to one if on 'take underground if eligible' protocol and 0 if not
               dplyr::mutate(
                 commute_mode_1991 = factor(dplyr::case_when(transit_1991 == "Underground" ~ "LU",
                                                             transit_1991 == "Train" ~ "Train",
                                                             !is.na(transit_1991) ~ "Other"),
                                            levels = c("LU", "Train", "Other")),
                 commute_mode_2001 = factor(dplyr::case_when(transit_2001 == "Underground" ~ "LU",
                                                             transit_2001 == "Train" ~ "Train",
                                                             !is.na(transit_2001) ~ "Other"),
                                            levels = c("LU", "Train", "Other")),
                 commute_mode_2011 = factor(dplyr::case_when(transit_2011 == "Underground" ~ "LU",
                                                             transit_2011 == "Train" ~ "Train",
                                                             !is.na(transit_2011) ~ "Other"),
                                            levels = c("LU", "Train", "Other"))
               ) %>%
               
               # Remove observations with social_class = "Armed forces" due to very few observations
               dplyr::filter((social_class_2001 != "Armed forces" | is.na(social_class_2001)) & (social_class_2011 != "Armed forces" | is.na(social_class_2011))) %>%
               
               # Remove observations with econ_activity = "Student" due to few observations
               dplyr::filter(econ_activity_2001 != "Student" | is.na(econ_activity_2001)) %>%
               
               reshape_decadal()

             ),

  ### Make male/female cohorts from static datasets - underground cohort
  tar_target(data_underground_train_commuters_1991_continuous_exposure_male,
             
             dplyr::filter(data_underground_train_commuters_1991_continuous_exposure, .data$sex == "Male") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(marital_status = if_else(marital_status %in% c("Divorced/separated",
                                                                     "Widowed/surviving partner"),
                                               "Other", marital_status),
                      ethnicity = if_else(ethnicity %in% c("Mixed", "Other"),
                                          "Other", ethnicity),
                      econ_activity = if_else(econ_activity %in% c("Student", "Other active"),
                                              "Other", econ_activity),
                      distance_to_work = if_else(distance_to_work %in% c("20-29km", ">30km"),
                                                 ">20km", distance_to_work))),

  tar_target(data_underground_train_commuters_1991_continuous_exposure_female,
           
             dplyr::filter(data_underground_train_commuters_1991_continuous_exposure, .data$sex == "Female") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(marital_status = if_else(marital_status %in% c("Divorced/separated",
                                                                     "Widowed/surviving partner"),
                                               "Other", marital_status),
                      ethnicity = if_else(ethnicity %in% c("Mixed", "Other"),
                                          "Other", ethnicity),
                      econ_activity = if_else(econ_activity %in% c("Student", "Other active"),
                                              "Other", econ_activity),
                      distance_to_work = if_else(distance_to_work %in% c("20-29km", ">30km"),
                                                 ">20km", distance_to_work))),

  ### Make male/female cohorts from multi-wave datasets - underground cohort
  tar_target(data_underground_train_commuters_multi_wave_continuous_exposure_male,

             dplyr::filter(data_underground_train_commuters_multi_wave_continuous_exposure, .data$sex_1 == "Male") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(across(starts_with("marital_status"), ~ if_else(. %in% c("Divorced/separated",
                                                                               "Widowed/surviving partner"),
                                                                      "Other", .)),
                      across(starts_with("ethnicity"), ~ if_else(. %in% c("Mixed", "Other"),
                                                                 "Other", .)),
                      across(starts_with("econ_activity"), ~ if_else(. %in% c("Student", "Other active"),
                                                                     "Other", .)),
                      across(starts_with("distance_to_work"), ~ if_else(. %in% c("20-29km", ">30km"),
                                                                        ">20km", .)))),

  tar_target(data_underground_train_commuters_multi_wave_continuous_exposure_female,

             dplyr::filter(data_underground_train_commuters_multi_wave_continuous_exposure, .data$sex_1 == "Female") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(across(starts_with("marital_status"), ~ if_else(. %in% c("Divorced/separated",
                                                                               "Widowed/surviving partner"),
                                                                      "Other", .)),
                      across(starts_with("ethnicity"), ~ if_else(. %in% c("Mixed", "Other"),
                                                                 "Other", .)),
                      across(starts_with("econ_activity"), ~ if_else(. %in% c("Student", "Other active"),
                                                                     "Other", .)),
                      across(starts_with("distance_to_work"), ~ if_else(. %in% c("20-29km", ">30km"),
                                                                        ">20km", .)))),

  ### Make male/female cohorts from static datasets - underground vs. train cohort
  tar_target(data_underground_train_commuters_1991_male,
             
             dplyr::filter(data_underground_train_commuters_1991, .data$sex == "Male") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(marital_status = if_else(marital_status %in% c("Divorced/separated",
                                                                     "Widowed/surviving partner"),
                                               "Other", marital_status),
                      ethnicity = if_else(ethnicity %in% c("Mixed", "Other"),
                                          "Other", ethnicity),
                      econ_activity = if_else(econ_activity %in% c("Student", "Other active"),
                                              "Other", econ_activity),
                      distance_to_work = if_else(distance_to_work %in% c("20-29km", ">30km"),
                                                 ">20km", distance_to_work))
             ),
  
  tar_target(data_underground_train_commuters_1991_female,
             
             dplyr::filter(data_underground_train_commuters_1991, .data$sex == "Female") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(marital_status = if_else(marital_status %in% c("Divorced/separated",
                                                                     "Widowed/surviving partner"),
                                               "Other", marital_status),
                      ethnicity = if_else(ethnicity %in% c("Mixed", "Other"),
                                          "Other", ethnicity),
                      econ_activity = if_else(econ_activity %in% c("Student", "Other active"),
                                              "Other", econ_activity),
                      distance_to_work = if_else(distance_to_work %in% c("20-29km", ">30km"),
                                                 ">20km", distance_to_work))),
  
  ### Make male/female cohorts from multi-wave datasets - underground vs. train cohort
  tar_target(data_underground_train_commuters_multi_wave_male,

             dplyr::filter(data_underground_train_commuters_multi_wave, .data$sex_1 == "Male") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(across(starts_with("marital_status"), ~ if_else(. %in% c("Divorced/separated",
                                                                     "Widowed/surviving partner"),
                                               "Other", .)),
                      across(starts_with("ethnicity"), ~ if_else(. %in% c("Mixed", "Other"),
                                          "Other", .)),
                      across(starts_with("econ_activity"), ~ if_else(. %in% c("Student", "Other active"),
                                              "Other", .)),
                      across(starts_with("distance_to_work"), ~ if_else(. %in% c("20-29km", ">30km"),
                                                 ">20km", .)))),

  tar_target(data_underground_train_commuters_multi_wave_female,

             dplyr::filter(data_underground_train_commuters_multi_wave, .data$sex_1 == "Female") %>% 
               
               # Collapse marital status into fewer categories due to small number of obs
               mutate(across(starts_with("marital_status"), ~ if_else(. %in% c("Divorced/separated",
                                                                               "Widowed/surviving partner"),
                                                                      "Other", .)),
                      across(starts_with("ethnicity"), ~ if_else(. %in% c("Mixed", "Other"),
                                                                 "Other", .)),
                      across(starts_with("econ_activity"), ~ if_else(. %in% c("Student", "Other active"),
                                                                     "Other", .)),
                      across(starts_with("distance_to_work"), ~ if_else(. %in% c("20-29km", ">30km"),
                                                                        ">20km", .)))),

  ##################################################################################################################
  ### RESHAPE DATASETS READY FOR LMTP ##############################################################################
  ##################################################################################################################

  # Here, we reshape our datasets into the correct format required to apply the lmtp package. We reshape to wide
  # format with indicator columns for mortality, plausible mortality, cancer, and plausible cancer in each possible
  # time period (1-31 for mortality, 1-24 for cancer). At present, we censor observations only when they have the event - 
  # i.e. we do not incorporate any other censoring, though this could change based on discussions with ONS. Note that we do not
  # censor units for e.g. cancer outcomes when they die. This is so we can treat death as a competing event as opposed to a censoring
  # event, as per the package instructions. For sequential analyses, we impute past levels of the covariates and treatment
  # up to the next available Census wave - e.g. we impute observed covariates in 1991 forward until 2001, when they are next
  # observed. This means we are kind of targeting an `ITT` style estimand.
  
  tar_target(data_underground_train_commuters_1991_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991)),

  tar_target(data_underground_train_commuters_1991_continuous_exposure_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_continuous_exposure)),

tar_target(data_underground_train_commuters_1991_male_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_male)),

tar_target(data_underground_train_commuters_1991_continuous_exposure_male_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_continuous_exposure_male)),

tar_target(data_underground_train_commuters_1991_female_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_female)),

tar_target(data_underground_train_commuters_1991_continuous_exposure_female_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_continuous_exposure_female)),

# Multi-wave data
tar_target(data_underground_train_commuters_multi_wave_continuous_exposure_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave_continuous_exposure)),

tar_target(data_underground_train_commuters_multi_wave_continuous_exposure_male_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave_continuous_exposure_male)),

tar_target(data_underground_train_commuters_multi_wave_continuous_exposure_female_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave_continuous_exposure_female)),

tar_target(data_underground_train_commuters_multi_wave_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave)),

tar_target(data_underground_train_commuters_multi_wave_male_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave_male)),

tar_target(data_underground_train_commuters_multi_wave_female_lmtp, reshape_for_lmtp(data_underground_train_commuters_multi_wave_female)),

  ##################################################################################################################
  ### GET SURVIVAL CURVES USING LMTP ###############################################################################
  ##################################################################################################################

  # In this section, we generate our main survival curves using the `lmtp` package.

  ### Static treatment, tube vs. train -----------------------------------------------------------------------------

  # Mortality
  tar_target(results_lmtp_mortality_underground_vs_train_static,

             get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                     trt = "underground",
                                     outcomes = paste0("mortality_", 1:31),
                                     baseline = c("sex",
                                                  "ethnicity",
                                                  "tenure",
                                                  "distance_to_work",
                                                  "long_term_illness",
                                                  "car_access",
                                                  "econ_activity",
                                                  "social_class",
                                                  "marital_status",
                                                  "pm25_a_mid",
                                                  "age",
                                                  "imd_quintile"),
                                     cens = paste0("cens_mortality_", 1:31),
                                     list_shift = list(NULL, 
                                                       static_binary_off),
                                     estimator = "lmtp_tmle",
                                     learners_outcome = c("SL.ranger",
                                                          "SL.glm",
                                                          "SL.glmnet",
                                                          "SL.mean"
                                                         ),
                                     learners_trt = c("SL.glm",
                                                      "SL.glmnet",
                                                      "SL.mean"
                                                      ),
                                     folds = 5)),

# Plausible mortality
tar_target(results_lmtp_plausible_mortality_underground_vs_train_static,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("plausible_mortality_", 1:31),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   compete = paste0("implausible_mortality_", 1:31),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

# Cancer
tar_target(results_lmtp_cancer_underground_vs_train_static,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

# Plausible cancer
tar_target(results_lmtp_plausible_cancer_underground_vs_train_static,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("plausible_cancer_", 1:25),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_plausible_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

### Static treatment, underground cohort ---------------------------------------------------------------------------

# Mortality
tar_target(results_lmtp_mortality_underground_static, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("sex", 
                                                "ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Plausible mortality - implausible mortality as competing event
tar_target(results_lmtp_plausible_mortality_underground_static, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("plausible_mortality_", 1:31),
                                   baseline = c("sex", 
                                                "ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   compete = paste0("implausible_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Cancer
tar_target(results_lmtp_cancer_underground_static, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("sex", 
                                                "ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

# Plausible cancer
tar_target(results_lmtp_plausible_cancer_underground_static, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("plausible_cancer_", 1:25),
                                   baseline = c("sex", 
                                                "ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_plausible_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

### Survival curves by sex - underground vs. train cohort -----------------------------------------------------------------------------------------

# Mortality
tar_target(results_lmtp_mortality_underground_vs_train_static_male,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_male_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

tar_target(results_lmtp_mortality_underground_vs_train_static_female,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_female_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Cancer
tar_target(results_lmtp_cancer_underground_vs_train_static_male,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_male_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

tar_target(results_lmtp_cancer_underground_vs_train_static_female,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_female_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

### Survival curves for mortality and cancer by sex - underground cohort -------------------------------------------------------------------

# Mortality
tar_target(results_lmtp_mortality_underground_static_male, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_male_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

tar_target(results_lmtp_mortality_underground_static_female, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_female_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)
           ),

# Cancer
tar_target(results_lmtp_cancer_underground_static_male, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_male_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

tar_target(results_lmtp_cancer_underground_static_female, 
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_female_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

### Cause-specific analysis for mortality - static -----------------------------------------------------------------

####################################################################################################################
### SURVIVAL CURVES - TIME-VARYING TREATMENT RULE ##################################################################
####################################################################################################################

### Underground vs. train ------------------------------------------------------------------------------------------
# Mortality
tar_target(results_lmtp_mortality_underground_vs_train_sequential,

           get_survival_curve_sparse_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                          wave_times = c(1, 11, 21),
                                   A = c("commute_mode_1",
                                         "commute_mode_11",
                                         "commute_mode_21"),
                                   outcome = paste0("mortality_", 1:31),
                                   W = c("sex_1",
                                                "ethnicity_1",
                                                "age_1"),
                                   L = lapply(c(1, 11, 21), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "imd_quintile"), "_", x)
                                   }),
                                   C = paste0("cens_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]}, 
                                                     function(data, trt){
                                                       a <- data[[trt]]
                                                       a[which(a == "LU")] <- "Train"
                                                       a
                                                     }),
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Plausible mortality
tar_target(results_lmtp_plausible_mortality_underground_vs_train_sequential,

           get_survival_curve_sparse_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                   wave_times = c(1, 11, 21),
                                   A = c("commute_mode_1",
                                         "commute_mode_11",
                                         "commute_mode_21"),
                                   outcome = paste0("plausible_mortality_", 1:31),
                                   W = c("sex_1",
                                                "ethnicity_1",
                                                "age_1"),
                                   L = lapply(c(1, 11, 21), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "imd_quintile"), "_", x)
                                   }),
                                   C = paste0("cens_mortality_", 1:31),
                                   D = paste0("implausible_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]}, 
                                                     function(data, trt){
                                                       a <- data[[trt]]
                                                       a[which(a == "LU")] <- "Train"
                                                       a
                                                     }),
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Cancer
tar_target(results_lmtp_cancer_underground_vs_train_sequential,

           get_survival_curve_sparse_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                   wave_times = c(1, 11, 21),
                                   A = c("commute_mode_1",
                                         "commute_mode_11",
                                         "commute_mode_21"),
                                   outcome = paste0("cancer_", 1:25),
                                   W = c("sex_1",
                                                "ethnicity_1",
                                                "age_1"),
                                   L = lapply(c(1, 11, 21), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "imd_quintile"), "_", x)
                                   }),
                                   C = paste0("cens_cancer_", 1:25),
                                   D = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]}, 
                                                     function(data, trt){
                                                       a <- data[[trt]]
                                                       a[which(a == "LU")] <- "Train"
                                                       a
                                                     }),
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

# Plausible cancer
tar_target(results_lmtp_plausible_cancer_underground_vs_train_sequential,

           get_survival_curve_sparse_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                   wave_times = c(1, 11, 21),
                                   A = c("commute_mode_1",
                                         "commute_mode_11",
                                         "commute_mode_21"),
                                   outcome = paste0("plausible_cancer_", 1:25),
                                   W = c("sex_1",
                                                "ethnicity_1",
                                                "age_1"),
                                   L = lapply(c(1, 11, 21), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "imd_quintile"), "_", x)
                                   }),
                                   C = paste0("cens_plausible_cancer_", 1:25),
                                   D = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]}, 
                                                     function(data, trt){
                                                       a <- data[[trt]]
                                                       a[which(a == "LU")] <- "Train"
                                                       a
                                                     }),
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                                        ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                                    ),
                                   folds = 5)),

### Underground cohort (if manage to figure out treatment rule) ----------------------------------------------------
# Mortality
tar_target(results_lmtp_mortality_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp,
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_11",
                                                "cumulative_pm25_tfl_21"),
                                   outcome = paste0("mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = c("pm25_tfl_mid_1", 
                                                  "pm25_tfl_mid_11", 
                                                  "pm25_tfl_mid_21"),
                                   W = c("sex_1", "ethnicity_1", "age_1"),
                                   L = lapply(c(1,11,21), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "underground_train_commuter",
                                              "imd_quintile"), "_", x)
                                   }),
                                   C = paste0("cens_mortality_", 1:31),
                                   folds = 5,
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ))
           ),

# Plausible mortality - implausible mortality as competing event
tar_target(results_lmtp_plausible_mortality_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp,
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_11",
                                                "cumulative_pm25_tfl_21"),
                                          outcome = paste0("plausible_mortality_", 1:31),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                              el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                              q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.7
                                                              ifelse(el & shifted > q_lo, shifted, a_t)
                                                            }),
                                          shift_vars = c("pm25_tfl_mid_1", 
                                                         "pm25_tfl_mid_11", 
                                                         "pm25_tfl_mid_21"),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,11,21), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_train_commuter",
                                                     "imd_quintile"), "_", x)
                                          }),
                                          C = paste0("cens_mortality_", 1:31),
                                          D = paste0("implausible_mortality_", 1:31),
                                          folds = 5,
                                          learners_outcome = c("SL.ranger",
                                                               "SL.glm",
                                                               "SL.glmnet",
                                                               "SL.mean"
                                          ),
                                          learners_trt = c("SL.ranger",
                                                           "SL.glm",
                                                           "SL.glmnet",
                                                           "SL.mean"
                                          ))),

# Cancer
tar_target(results_lmtp_cancer_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp,
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_11",
                                                "cumulative_pm25_tfl_21"),
                                          outcome = paste0("cancer_", 1:25),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                              el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                              q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.7
                                                              ifelse(el & shifted > q_lo, shifted, a_t)
                                                            }),
                                          shift_vars = c("pm25_tfl_mid_1", 
                                                         "pm25_tfl_mid_11", 
                                                         "pm25_tfl_mid_21"),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,11,21), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_train_commuter",
                                                     "imd_quintile"), "_", x)
                                          }),
                                          C = paste0("cens_cancer_", 1:25),
                                          D = paste0("mortality_", 1:25),
                                          folds = 5,
                                          learners_outcome = c("SL.ranger",
                                                               "SL.glm",
                                                               "SL.glmnet",
                                                               "SL.mean"
                                          ),
                                          learners_trt = c("SL.ranger",
                                                           "SL.glm",
                                                           "SL.glmnet",
                                                           "SL.mean"
                                          ))),

# Plausible cancer
tar_target(results_lmtp_plausible_cancer_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp,
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_11",
                                                "cumulative_pm25_tfl_21"),
                                          outcome = paste0("plausible_cancer_", 1:25),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                              el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                              q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.7
                                                              ifelse(el & shifted > q_lo, shifted, a_t)
                                                            }),
                                          shift_vars = c("pm25_tfl_mid_1", 
                                                         "pm25_tfl_mid_11", 
                                                         "pm25_tfl_mid_21"),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,11,21), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_train_commuter",
                                                     "imd_quintile"), "_", x)
                                          }),
                                          C = paste0("cens_plausible_cancer_", 1:25),
                                          D = paste0("mortality_", 1:25),
                                          folds = 5,
                                          learners_outcome = c("SL.ranger",
                                                               "SL.glm",
                                                               "SL.glmnet",
                                                               "SL.mean"
                                          ),
                                          learners_trt = c("SL.ranger",
                                                           "SL.glm",
                                                           "SL.glmnet",
                                                           "SL.mean"
                                          ))),

####################################################################################################################
### ROBUSTNESS CHECKS ##############################################################################################
####################################################################################################################

### Negative outcome control - implausible mortality, underground vs. train
tar_target(results_lmtp_implausible_mortality_underground_vs_train_static,
           
           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                   trt = "underground",
                                   outcomes = paste0("implausible_mortality_", 1:31),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   compete = paste0("plausible_mortality_", 1:31),
                                   list_shift = list(NULL, 
                                                     static_binary_off),
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

### IPW balance plot for underground vs. train cohort --------------------------------------------------------------

tar_target(results_treated_mortality_underground_vs_train_static,

           list(lmtp::lmtp_tmle(data_underground_train_commuters_1991_lmtp,
                               trt = "underground",
                               outcome = "mortality_1",
                               baseline = c("sex",
                                 "ethnicity",
                                 "tenure",
                                 "distance_to_work",
                                 "long_term_illness",
                                 "car_access",
                                 "econ_activity",
                                 "social_class",
                                 "marital_status",
                                 "pm25_a_mid",
                                 "age",
                                 "imd_quintile"),
                               cens = "cens_mortality_1",
                               shift = NULL,
                               learners_outcome = c("SL.glm"
                               ),
                               learners_trt = c("SL.glm",
                                                "SL.glmnet",
                                                "SL.mean"
                               ),
                               folds = 5))
           ),

tar_target(results_untreated_mortality_underground_vs_train_static,

           list(lmtp::lmtp_tmle(data_underground_train_commuters_1991_lmtp,
                               trt = "underground",
                               outcome = "mortality_1",
                               baseline = c("sex",
                                            "ethnicity",
                                            "tenure",
                                            "distance_to_work",
                                            "long_term_illness",
                                            "car_access",
                                            "econ_activity",
                                            "social_class",
                                            "marital_status",
                                            "pm25_a_mid",
                                            "age",
                                            "imd_quintile"),
                               cens = "cens_mortality_1",
                               shift = static_binary_off,
                               learners_outcome = c("SL.glm"
                               ),
                               learners_trt = c("SL.glm",
                                                "SL.glmnet",
                                                "SL.mean"
                               ),
                               folds = 5))
),

tar_target(data_underground_train_commuters_1991_lmtp_ipw,

           data_underground_train_commuters_1991_lmtp %>%

             dplyr::mutate(ipw_untreated = results_untreated_mortality_underground_vs_train_static[[1]][["density_ratios"]][,1],
                    ipw = if_else(underground == 1, 1, pmax(ipw_untreated - 1, 0)))

             ),

tar_target(data_underground_train_commuters_multi_wave_lmtp_ipw,
           
           data_underground_train_commuters_multi_wave_lmtp %>%
             
             dplyr::left_join(data_underground_train_commuters_1991_lmtp_ipw %>%
                                dplyr::select(coreno, ipw),
                              by = "coreno") %>%
             dplyr::filter(!is.na(ipw))
           
),

### Compare results between LMTP, IPW and unweighted ---------------------------------------------------------------

# Get bootstrap datasets of underground vs. train cohort
  tar_rep(
    boot_data_underground_train_commuters_1991_lmtp,
    data_underground_train_commuters_1991_lmtp %>%
      dplyr::select("coreno", starts_with("mortality"), starts_with("cens_mortality"), "underground", c("sex",
                                                                                                 "ethnicity",
                                                                                                 "tenure",
                                                                                                 "distance_to_work",
                                                                                                 "long_term_illness",
                                                                                                 "car_access",
                                                                                                 "econ_activity",
                                                                                                 "social_class",
                                                                                                 "marital_status",
                                                                                                 "pm25_a_mid",
                                                                                                 "age",
                                                                                                 "imd_quintile")) %>%
    bootstrap_sample("coreno"),
    batches = 25,
    reps = 40
  ),

# Get IPW survival curves for main dataset
tar_target(main_results_survival_curve_mortality_underground_vs_train_static_ipw,

           get_survival_curve_ipw(data_underground_train_commuters_1991_lmtp,
                                  id_var = "coreno",
                                  outcome_var = "mortality",
                                  cens_var = "cens_mortality",
                                  trt_var = "underground",
                                  covars = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                  weighted = TRUE
           )

),

# Get IPW survival curves for bootstrapped datasets
tar_rep2(
  boot_results_survival_curve_mortality_underground_vs_train_static_ipw,

  get_survival_curve_ipw(boot_data_underground_train_commuters_1991_lmtp,
                         id_var = "coreno",
                         outcome_var = "mortality",
                         cens_var = "cens_mortality",
                         trt_var = "underground",
                        covars = c("sex",
                                    "ethnicity",
                                    "tenure",
                                    "distance_to_work",
                                    "long_term_illness",
                                    "car_access",
                                    "econ_activity",
                                    "social_class",
                                    "marital_status",
                                    "pm25_a_mid",
                                    "age",
                                   "imd_quintile"),
                         weighted = TRUE
                         ),
  boot_data_underground_train_commuters_1991_lmtp
),

# Get unweighted survival curves in main data
tar_target(main_results_survival_curve_mortality_underground_vs_train_static_unweighted,

           get_survival_curve_ipw(data_underground_train_commuters_1991_lmtp,
                                  id_var = "coreno",
                                  outcome_var = "mortality",
                                  cens_var = "cens_mortality",
                                  trt_var = "underground",
                                  covars = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                  weighted = FALSE
           )

           ),

# Get unweighted survival curves for bootstrapped datasets
tar_rep2(
  boot_results_survival_curve_mortality_underground_vs_train_static_unweighted,

  get_survival_curve_ipw(boot_data_underground_train_commuters_1991_lmtp,
                         id_var = "coreno",
                         outcome_var = "mortality",
                         cens_var = "cens_mortality",
                         trt_var = "underground",
                         covars = c("sex",
                                    "ethnicity",
                                    "tenure",
                                    "distance_to_work",
                                    "long_term_illness",
                                    "car_access",
                                    "econ_activity",
                                    "social_class",
                                    "marital_status",
                                    "pm25_a_mid",
                                    "age",
                                    "imd_quintile"),
                         weighted = FALSE
  ),
  boot_data_underground_train_commuters_1991_lmtp
),

# Get g-formula survival curves in main data
tar_target(main_results_survival_curve_mortality_underground_vs_train_static_g_formula,

           get_survival_curve_g_formula(data_underground_train_commuters_1991_lmtp,
                                  id_var = "coreno",
                                  outcome_var = "mortality",
                                  cens_var = "cens_mortality",
                                  trt_var = "underground",
                                  covars = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile")
           )

),

# Get g_formula survival curves for bootstrapped datasets
tar_rep2(
  boot_results_survival_curve_mortality_underground_vs_train_static_g_formula,

  get_survival_curve_g_formula(boot_data_underground_train_commuters_1991_lmtp,
                         id_var = "coreno",
                         outcome_var = "mortality",
                         cens_var = "cens_mortality",
                         trt_var = "underground",
                         covars = c("sex",
                                    "ethnicity",
                                    "tenure",
                                    "distance_to_work",
                                    "long_term_illness",
                                    "car_access",
                                    "econ_activity",
                                    "social_class",
                                    "marital_status",
                                    "pm25_a_mid",
                                    "age",
                                    "imd_quintile")
  ),
  boot_data_underground_train_commuters_1991_lmtp
),

tar_target(disclosure_start_mortality_underground_vs_train_static,
           
           which(vapply(paste0("mortality_", 1:31),
                        function(col) sum(data_underground_train_commuters_1991_lmtp[[col]] == 1, na.rm = TRUE),
                        integer(1)) >= 10)[1]),

# Join bootstrap pointwise CIs to main results
tar_target(results_survival_curve_mortality_underground_vs_train_static_unweighted,

           list(
           "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_unweighted %>%

             dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(mtp_id, t)) %>%

             dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_unweighted, by = c("t", "mtp_id")) %>%
             dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static),

           "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_unweighted %>%

             dplyr::select(mtp_id, t, surv, tar_seed) %>%

             tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

             dplyr::mutate(surv_diff = surv_2 - surv_1) %>%

             dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%

             dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_unweighted %>%

                                dplyr::select(mtp_id, t, surv) %>%

                                tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

                                dplyr::mutate(surv_diff = surv_2 - surv_1), by = "t") %>%

             dplyr::select(-c(surv_2, surv_1)) %>%
             dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static)
           )
           ),

tar_target(results_survival_curve_mortality_underground_vs_train_static_ipw,

           list(
             "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_ipw %>%

               dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(mtp_id, t)) %>%

               dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_ipw, by = c("t", "mtp_id")) %>%
               dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static),

             "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_ipw %>%

               dplyr::select(mtp_id, t, surv, tar_seed) %>%

               tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

               dplyr::mutate(surv_diff = surv_2 - surv_1) %>%

               dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%

               dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_ipw %>%

                                  dplyr::select(mtp_id, t, surv) %>%

                                  tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

                                  dplyr::mutate(surv_diff = surv_2 - surv_1), by = "t") %>%

               dplyr::select(-c(surv_2, surv_1)) %>%
               dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static)
           )
),

tar_target(results_survival_curve_mortality_underground_vs_train_static_g_formula,

           list(
             "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_g_formula %>%

               dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(mtp_id, t)) %>%

               dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_g_formula, by = c("t", "mtp_id")) %>%
               dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static),

             "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_g_formula %>%

               dplyr::select(mtp_id, t, surv, tar_seed) %>%

               tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

               dplyr::mutate(surv_diff = surv_2 - surv_1) %>%

               dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%

               dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_g_formula %>%

                                  dplyr::select(mtp_id, t, surv) %>%

                                  tidyr::pivot_wider(names_from = mtp_id, values_from = surv, names_prefix = "surv_") %>%

                                  dplyr::mutate(surv_diff = surv_2 - surv_1), by = "t") %>%

               dplyr::select(-c(surv_2, surv_1)) %>%
               dplyr::filter(t >= disclosure_start_mortality_underground_vs_train_static)
           )
),

# Make plots of results from unweighted + IPW + g-formula analysis

tar_target(plot_survival_curve_unweighted_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_unweighted,
                                    time_var = t,
                                    outcome_var = surv,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(y = "") +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Unweighted",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
           ),

tar_target(plot_survival_curve_ipw_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_ipw,
                                    time_var = t,
                                    outcome_var = surv,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
                                      labs(x = "",
                                           y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "IPW",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_g_formula_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_g_formula,
                                    time_var = t,
                                    outcome_var = surv,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "g-formula",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_tmle_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static,
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "TMLE",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_unweighted_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_unweighted,
                                         time_var = t,
                                         outcome_var = surv_diff,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "")
           ),

tar_target(plot_diff_survival_curve_ipw_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_ipw,
                                         time_var = t,
                                         outcome_var = surv_diff,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_g_formula_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_g_formula,
                                         time_var = t,
                                         outcome_var = surv_diff,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_tmle_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

### LOCO analysis for static mortality curves ----------------------------------------------------------------------

# Get results for specific LOO covariates -------------------------------------------------------------------------

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_sex,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                               trt = "underground",
                                               outcomes = paste0("mortality_", 1:31),
                                               baseline = c(#"sex",
                                                            "ethnicity",
                                                            "tenure",
                                                            "distance_to_work",
                                                            "long_term_illness",
                                                            "car_access",
                                                            "econ_activity",
                                                            "social_class",
                                                            "marital_status",
                                                            "pm25_a_mid",
                                                            "age",
                                                            "imd_quintile"),
                                               cens = paste0("cens_mortality_", 1:31),
                                               list_shift = list(NULL, 
                                                                 static_binary_off),
                                               estimator = "lmtp_tmle",
                                               learners_outcome = c("SL.ranger",
                                                                    "SL.glm",
                                                                    "SL.glmnet",
                                                                    "SL.mean"
                                               ),
                                               learners_trt = c("SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                               ),
                                               folds = 5),
           loo_covariate = "sex")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_ethnicity,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             #"ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "ethnicity")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_tenure,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             #"tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "tenure")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_distance_to_work,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             #"distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "distance_to_work")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_long_term_illness,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             #"long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "long_term_illness")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_car_access,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             #"car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "car_access")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_econ_activity,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             #"econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "econ_activity")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_social_class,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             #"social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "social_class")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_marital_status,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             #"marital_status",
                                             "pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "marital_status")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_pm25_a_mid,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             #"pm25_a_mid",
                                             "age",
                                             "imd_quintile"),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "pm25_a_mid")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_age,

           list(

           get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                           trt = "underground",
                                           outcomes = paste0("mortality_", 1:31),
                                           baseline = c("sex",
                                             "ethnicity",
                                             "tenure",
                                             "distance_to_work",
                                             "long_term_illness",
                                             "car_access",
                                             "econ_activity",
                                             "social_class",
                                             "marital_status",
                                             "pm25_a_mid",
                                             #"age",
                                             "imd_quintile"
                                             ),
                                           cens = paste0("cens_mortality_", 1:31),
                                           list_shift = list(NULL, 
                                                             static_binary_off),
                                           estimator = "lmtp_tmle",
                                           learners_outcome = c("SL.ranger",
                                                                "SL.glm",
                                                                "SL.glmnet",
                                                                "SL.mean"
                                           ),
                                           learners_trt = c("SL.glm",
                                                            "SL.glmnet",
                                                            "SL.mean"
                                           ),
                                           folds = 5),
           loo_covariate = "age")),

tar_target(results_loco_lmtp_mortality_underground_vs_train_static_imd_quintile,
           
           list(
             
             get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp,
                                     trt = "underground",
                                     outcomes = paste0("mortality_", 1:31),
                                     baseline = c("sex",
                                                  "ethnicity",
                                                  "tenure",
                                                  "distance_to_work",
                                                  "long_term_illness",
                                                  "car_access",
                                                  "econ_activity",
                                                  "social_class",
                                                  "marital_status",
                                                  "pm25_a_mid",
                                                  "age"#,
                                                  #"imd_quintile"
                                     ),
                                     cens = paste0("cens_mortality_", 1:31),
                                     list_shift = list(NULL, 
                                                       static_binary_off),
                                     estimator = "lmtp_tmle",
                                     learners_outcome = c("SL.ranger",
                                                          "SL.glm",
                                                          "SL.glmnet",
                                                          "SL.mean"
                                     ),
                                     learners_trt = c("SL.glm",
                                                      "SL.glmnet",
                                                      "SL.mean"
                                     ),
                                     folds = 5),
             loo_covariate = "imd_quintile")),

## Combine LOCO results together
tar_target(results_loco_lmtp_mortality_underground_vs_train_static,

           combine_objects(list(results_loco_lmtp_mortality_underground_vs_train_static_sex,
                                results_loco_lmtp_mortality_underground_vs_train_static_ethnicity,
                                results_loco_lmtp_mortality_underground_vs_train_static_tenure,
                                results_loco_lmtp_mortality_underground_vs_train_static_distance_to_work,
                                results_loco_lmtp_mortality_underground_vs_train_static_long_term_illness,
                                results_loco_lmtp_mortality_underground_vs_train_static_car_access,
                                results_loco_lmtp_mortality_underground_vs_train_static_econ_activity,
                                results_loco_lmtp_mortality_underground_vs_train_static_social_class,
                                results_loco_lmtp_mortality_underground_vs_train_static_marital_status,
                                results_loco_lmtp_mortality_underground_vs_train_static_pm25_a_mid,
                                results_loco_lmtp_mortality_underground_vs_train_static_age,
                                results_loco_lmtp_mortality_underground_vs_train_static_imd_quintile))),

### Underground cohort - filter on timewalk variable ---------------------------------------------------------------
# Mortality
tar_target(results_timewalk_lmtp_mortality_underground_static,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
                                     filter(qual_timewalk == 1,
                                            distance_to_work != ">30km",
                                            !econ_activity %in% c("Student",
                                                                  "Other active")), # Small counts
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

# Plausible mortality - implausible mortality as competing event
tar_target(results_timewalk_lmtp_mortality_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp %>%
                                            filter(qual_timewalk_1 == 1,
                                                    distance_to_work_1 != ">30km",
                                                    !econ_activity_1 %in% c("Student",
                                                                          "Other active"),
                                                   is.na(tenure_11) | tenure_11 != "Other",
                                                   is.na(tenure_6) | tenure_6 != "Other",
                                                   is.na(social_class_11) | social_class_11 != "Unskilled",
                                                   marital_status_1 != "Widowed/surviving partner"),
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_11",
                                                "cumulative_pm25_tfl_21"),
                                          outcome = paste0("mortality_", 1:31),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                              el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                              q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.7
                                                              ifelse(el & shifted > q_lo, shifted, a_t)
                                                            }),
                                          shift_vars = c("pm25_tfl_mid_1", 
                                                         "pm25_tfl_mid_11", 
                                                         "pm25_tfl_mid_21"),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,11,21), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_train_commuter",
                                                     "imd_quintile"), "_", x)
                                          }),
                                          C = paste0("cens_mortality_", 1:31),
                                          folds = 5,
                                          learners_outcome = c("SL.ranger",
                                                               "SL.glm",
                                                               "SL.glmnet",
                                                               "SL.mean"
                                          ),
                                          learners_trt = c("SL.ranger",
                                                           "SL.glm",
                                                           "SL.glmnet",
                                                           "SL.mean"
                                          ))
           ),

# Cancer
tar_target(results_timewalk_lmtp_cancer_underground_static,

           get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
                                     filter(qual_timewalk == 1,
                                            distance_to_work != ">30km",
                                            !econ_activity %in% c("Student",
                                                                  "Other active")),
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:25),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_cancer_", 1:25),
                                   compete = paste0("mortality_", 1:25),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                       el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                       q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.7
                                                       ifelse(el & shifted > q_lo, shifted, a_t)
                                                     }),
                                   shift_vars = "pm25_tfl_mid",
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.ranger",
                                                        "SL.glm",
                                                        "SL.glmnet",
                                                        "SL.mean"),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"),
                                   folds = 5)),

# Plausible cancer
tar_target(results_timewalk_lmtp_cancer_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_train_commuters_multi_wave_continuous_exposure_lmtp %>%
                                            filter(qual_timewalk_1 == 1,
                                                   distance_to_work_1 != ">30km",
                                                   !econ_activity_1 %in% c("Student",
                                                                           "Other active"),
                                                   is.na(tenure_11) | tenure_11 != "Other",
                                                   is.na(tenure_6) | tenure_6 != "Other",
                                                   is.na(social_class_11) | social_class_11 != "Unskilled",
                                                   marital_status_1 != "Widowed/surviving partner"),
                                          wave_times = c(1,11,21),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_21",
                                                "cumulative_pm25_tfl_21"),
                                          outcome = paste0("cancer_", 1:25),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
                                                              el <- (avg_exposure_tfl > 20) %in% TRUE & !is.na(a_t) & a_t > 0
                                                              q_lo <- ave(ifelse(el, a_t, NA), dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.7
                                                              ifelse(el & shifted > q_lo, shifted, a_t)
                                                            }),
                                          shift_vars = c("pm25_tfl_mid_1", 
                                                         "pm25_tfl_mid_11", 
                                                         "pm25_tfl_mid_21"),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,11,21), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_train_commuter",
                                                     "imd_quintile"), "_", x)
                                          }),
                                          C = paste0("cens_cancer_", 1:25),
                                          D = paste0("mortality_", 1:25),
                                          folds = 5,
                                          learners_outcome = c("SL.ranger",
                                                               "SL.glm",
                                                               "SL.glmnet",
                                                               "SL.mean"
                                          ),
                                          learners_trt = c("SL.ranger",
                                                           "SL.glm",
                                                           "SL.glmnet",
                                                           "SL.mean"
                                          ))
           ),

### Density weights for underground shift intervention

tar_target(results_shifted_underground_mortality_static,
           
           {
             d <- data_underground_train_commuters_1991_continuous_exposure_lmtp
             cens_vars <- paste0("cens_mortality_", 1:31)
             d_shifted <- d
             d_shifted$cumulative_pm25_tfl <- with(d, {
               q_lo <- ave(cumulative_pm25_tfl, distance_to_work,
                           FUN = function(x) quantile(x, 0.05, na.rm = TRUE))
               shifted <- cumulative_pm25_tfl * 0.7
               ifelse(shifted > q_lo & pm25_tfl_mid > 20, shifted, cumulative_pm25_tfl)
             })
             d_shifted[cens_vars] <- 1
           
           
           lmtp_survival(data = d, 
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:31),
                                   baseline = c("sex",
                                                "ethnicity",
                                                "tenure",
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access",
                                                "econ_activity",
                                                "social_class",
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age",
                                                "imd_quintile"),
                                   cens = paste0("cens_mortality_", 1:31),
                                   shifted = d_shifted,
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)
           }),

tar_target(plot_hist_density_ratios_underground_static,
           
           ggplot() + 
             
             geom_histogram(
               aes(
                 x = results_shifted_underground_mortality_static[[1]][["density_ratios"]][which(results_shifted_underground_mortality_static[[1]][["density_ratios"]][,1] > 0),1],
                 y = after_stat(density)),
               colour = "white",
               fill = "#0072B2",
               alpha = 0.5
               ) + 
             plot_opts +
             labs(x = "Density ratio",
                  y = "Density")
           ),

####################################################################################################################
### MAKE PLOTS OF SURVIVAL CURVES ##################################################################################
####################################################################################################################

### Static analysis, tube vs. train --------------------------------------------------------------------------------
tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static,
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Mortality, static",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
           ),

tar_target(plot_survival_curve_lmtp_cancer_underground_vs_train_static,

           make_plot_survival_curve(results = results_lmtp_cancer_underground_vs_train_static,
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Cancer, static",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_vs_train_static,

           make_plot_survival_curve(results = results_lmtp_plausible_mortality_underground_vs_train_static,
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(y = "",
                  x = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Plausible mortality, static",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_vs_train_static,

           make_plot_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_static,
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Plausible cancer, static",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_plausible_mortality_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_lmtp_plausible_mortality_underground_vs_train_static,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_lmtp_cancer_underground_vs_train_static,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_vs_train_static,

           make_plot_diff_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_static,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

### Sequential analysis, tube vs. train ----------------------------------------------------------------------------
tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_sequential,

           make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_sequential,
                                    time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Mortality, sequential",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_vs_train_sequential,

           make_plot_survival_curve(results = results_lmtp_cancer_underground_vs_train_sequential,
                                    time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "Years since 1991 Census",
                  y = "") +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Cancer, sequential",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_vs_train_sequential,

           make_plot_survival_curve(results = results_lmtp_plausible_mortality_underground_vs_train_sequential,
                                    time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Plausible mortality, sequential",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential,

           make_plot_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_sequential,
                                    time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = "Observed",
                                                   "2" = "Train")) +
             labs(x = "Years since 1991 Census",
                  y = "") +
             annotate("text",
                      x = 1,
                      y = 72,
                      label = "Plausible cancer, sequential",
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_sequential,

           make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_sequential,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +

             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             labs(y = "",
                  x = "")
),

tar_target(plot_diff_survival_curve_lmtp_plausible_mortality_underground_vs_train_sequential,

           make_plot_diff_survival_curve(results = results_lmtp_plausible_mortality_underground_vs_train_sequential,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +

             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             labs(y = "",
                  x = "")
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_vs_train_sequential,

           make_plot_diff_survival_curve(results = results_lmtp_cancer_underground_vs_train_sequential,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "Years since 1991 Census")
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential,

           make_plot_diff_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_sequential,
                                         time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "Years since 1991 Census")
),

### Static analysis, tube cohort -----------------------------------------------------------------------------------
tar_target(plot_survival_curve_lmtp_mortality_underground_static,
           
           results_lmtp_mortality_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Mortality, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_static,
           
           results_lmtp_cancer_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Cancer, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_static,
           
           results_lmtp_plausible_mortality_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Plausible mortality, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_static,
           
           results_lmtp_plausible_cancer_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Plausible cancer, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static,
           
           results_lmtp_mortality_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_plausible_mortality_underground_static,
           
           results_lmtp_plausible_mortality_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_static,
           
           results_lmtp_cancer_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) 
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_static,
           
           results_lmtp_plausible_cancer_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) + 
             labs (y = "",
                   x = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) 
),

tar_target(plot_survival_curve_lmtp_mortality_underground_sequential,
           
           results_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
            make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Mortality, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_sequential,
           
           results_lmtp_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
           make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Years since 1991 Census",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Cancer, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_sequential,
           
           results_lmtp_plausible_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Plausible mortality, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_sequential,
           
           results_lmtp_plausible_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Years since 1991 Census",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Plausible cancer, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_sequential,
           
           results_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_plausible_mortality_underground_sequential,
           
           results_lmtp_plausible_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_sequential,
           
           results_lmtp_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "Years since 1991 Census")
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_sequential,
           
           results_lmtp_plausible_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) + 
             labs (y = "",
                   x = "Years since 1991 Census")
),

### Plots for timewalk filter --------------------------------------------------------------------------------------

tar_target(plot_survival_curve_lmtp_mortality_underground_static_timewalk,
           
           results_timewalk_lmtp_mortality_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival (percentage points, pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Mortality, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_static_timewalk,
           
           results_timewalk_lmtp_cancer_underground_static %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Cancer, static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_timewalk,
           
           results_timewalk_lmtp_mortality_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival difference (pp)") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_static_timewalk,
           
           results_timewalk_lmtp_cancer_underground_static %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) 
),

tar_target(plot_survival_curve_lmtp_mortality_underground_sequential_timewalk,
           
           results_timewalk_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Mortality, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_sequential_timewalk,
           
           results_timewalk_lmtp_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("Observed PM"[2.5]~"dose"),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Years since 1991 Census",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 72, 
                      label = "Cancer, sequential", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_sequential_timewalk,
           
           results_timewalk_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_sequential_timewalk,
           
           results_timewalk_lmtp_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "",
                  x = "Years since 1991 Census")
),

####################################################################################################################
### MAKE PATCHWORK PLOTS FOR PUBLICATION ###########################################################################
####################################################################################################################

### Main results ---------------------------------------------------------------------------------------------------

tar_target(patchwork_survival_curves_lmtp_main_underground_vs_train,

           (grid_panels(
             stack_panel(plot_survival_curve_lmtp_mortality_underground_vs_train_static,
                         plot_survival_curve_lmtp_mortality_underground_vs_train_sequential),
                         stack_panel(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static,
                         plot_diff_survival_curve_lmtp_mortality_underground_vs_train_sequential),
                         stack_panel(plot_survival_curve_lmtp_cancer_underground_vs_train_static,
                         plot_survival_curve_lmtp_cancer_underground_vs_train_sequential),
                         stack_panel(plot_diff_survival_curve_lmtp_cancer_underground_vs_train_static,
                         plot_diff_survival_curve_lmtp_cancer_underground_vs_train_sequential),
             legend_position = "bottom"
           )) %>%
             ggsave("For publication/Main/figure_3.png", ., width = 180, units = "mm", dpi = 700, bg = "white")),

tar_target(patchwork_survival_curves_lmtp_main_underground,
           
           (grid_panels(
             stack_panel(plot_survival_curve_lmtp_mortality_underground_static,
                         plot_survival_curve_lmtp_mortality_underground_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_mortality_underground_static,
                         plot_diff_survival_curve_lmtp_mortality_underground_sequential),
             stack_panel(plot_survival_curve_lmtp_cancer_underground_static,
                         plot_survival_curve_lmtp_cancer_underground_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_cancer_underground_static,
                         plot_diff_survival_curve_lmtp_cancer_underground_sequential),
             legend_position = "bottom"
           )) %>%
             ggsave("For publication/Main/figure_4.png", ., width = 180, units = "mm", dpi = 700, bg = "white")),

### Supplementary results --------------------------------------------------------------------------------------------

tar_target(patchwork_survival_curves_lmtp_supplementary_underground_vs_train,

           (grid_panels(
             stack_panel(plot_survival_curve_lmtp_plausible_mortality_underground_vs_train_static,
                         plot_survival_curve_lmtp_plausible_mortality_underground_vs_train_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_plausible_mortality_underground_vs_train_static,
                         plot_diff_survival_curve_lmtp_plausible_mortality_underground_vs_train_sequential),
             stack_panel(plot_survival_curve_lmtp_plausible_cancer_underground_vs_train_static,
                         plot_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_plausible_cancer_underground_vs_train_static,
                         plot_diff_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential),
             legend_position = "bottom"
           )) %>%
             ggsave("For publication/Supplementary/figure_1.png", ., width = 180, units = "mm", dpi = 700, bg = "white")),

tar_target(patchwork_survival_curves_lmtp_supplementary_underground,
           
           (grid_panels(
             stack_panel(plot_survival_curve_lmtp_plausible_mortality_underground_static,
                         plot_survival_curve_lmtp_plausible_mortality_underground_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_plausible_mortality_underground_static,
                         plot_diff_survival_curve_lmtp_plausible_mortality_underground_sequential),
             stack_panel(plot_survival_curve_lmtp_plausible_cancer_underground_static,
                         plot_survival_curve_lmtp_plausible_cancer_underground_sequential),
             stack_panel(plot_diff_survival_curve_lmtp_plausible_cancer_underground_static,
                         plot_diff_survival_curve_lmtp_plausible_cancer_underground_sequential),
             legend_position = "bottom"
           )) %>%
             ggsave("For publication/Supplementary/figure_2.png", ., width = 180, units = "mm", dpi = 700, bg = "white")),

tar_target(patchwork_diff_survival_curves_lmtp_by_sex_static,
           
           dplyr::bind_rows(
             diff_by_sex_data(results_lmtp_mortality_underground_vs_train_static_male,
                              results_lmtp_mortality_underground_vs_train_static_female,
                              panel = "Mortality, binary exposure"),
             diff_by_sex_data(results_lmtp_cancer_underground_vs_train_static_male,
                              results_lmtp_cancer_underground_vs_train_static_female,
                              panel = "Cancer, binary exposure"),
             diff_by_sex_data(results_lmtp_mortality_underground_static_male,
                              results_lmtp_mortality_underground_static_female,
                              panel = "Mortality, continuous exposure",
                              time_fun = function(t) t*2 + (t == max(t))),
             diff_by_sex_data(results_lmtp_cancer_underground_static_male,
                              results_lmtp_cancer_underground_static_female,
                              panel = "Cancer, continuous exposure",
                              time_fun = function(t) t*2 + (t == max(t)))
           ) %>%
             make_plot_diff_survival_curve_sex_grid() %>%

             ggsave("For publication/Supplementary/figure_3.png", ., width = 180, units = "mm", dpi = 700, bg = "white")
           ),

### Robustness checks ---------------------------------------------------------------------------------------------

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_loco,

           (purrr::map(results_loco_lmtp_mortality_underground_vs_train_static,
                      ~ dplyr::mutate(.x, loo_covariate = factor(unname(loco_labels[loo_covariate]),
                                                                 levels = unname(loco_labels)))) %>%

             make_plot_diff_survival_curve(time_var = time,
                                           outcome_var = estimate,
                                           conf_low_var = conf.low,
                                           conf_high_var = conf.high) +
             facet_wrap(~loo_covariate, labeller = label_parsed) + 
              labs(y = "Survival\ndifference (pp)",
                   x = "Years since 1991")) %>%
             ggsave("For publication/Main/figure_5.png", ., width = 180, units = "mm", dpi = 700, bg = "white")),

tar_target(plot_robustness_survival_curve_lmtp_underground_timewalk,

           (grid_panels(
             stack_panel(plot_survival_curve_lmtp_mortality_underground_static_timewalk,
                         plot_survival_curve_lmtp_mortality_underground_sequential_timewalk),
             stack_panel(plot_diff_survival_curve_lmtp_mortality_underground_static_timewalk,
                         plot_diff_survival_curve_lmtp_mortality_underground_sequential_timewalk),
             stack_panel(plot_survival_curve_lmtp_cancer_underground_static_timewalk,
                         plot_survival_curve_lmtp_cancer_underground_sequential_timewalk),
             stack_panel(plot_diff_survival_curve_lmtp_cancer_underground_static_timewalk,
                         plot_diff_survival_curve_lmtp_cancer_underground_sequential_timewalk),
             legend_position = "bottom"
           )) %>%
             ggsave("For publication/Supplementary/figure_4.png", ., width = 180, units = "mm", dpi = 700, bg = "white")
           ),

tar_target(plot_survival_curves_lmtp_ipw_unweighted,

           (make_patchwork_plot(list = list(plot_survival_curve_tmle_mortality_underground_vs_train_static,
                                            plot_diff_survival_curve_tmle_mortality_underground_vs_train_static,
                                            plot_survival_curve_ipw_mortality_underground_vs_train_static,
                                            plot_diff_survival_curve_ipw_mortality_underground_vs_train_static,
                                            plot_survival_curve_g_formula_mortality_underground_vs_train_static,
                                            plot_diff_survival_curve_g_formula_mortality_underground_vs_train_static,
                                            plot_survival_curve_unweighted_mortality_underground_vs_train_static,
                                            plot_diff_survival_curve_unweighted_mortality_underground_vs_train_static),
                                legend_position = "bottom",
                                guides = "collect",
                                ncol = 2)) %>%
             ggsave("For publication/Supplementary/figure_5.png", ., width = 180, units = "mm", dpi = 700, bg = "white")
           ),


  ##################################################################################################################
  ### GET IPW FOR MAIN ANALYSIS COHORTS ############################################################################
  ##################################################################################################################

#   # Generate IPW version of multi-wave dataset
#   tar_target(data_underground_train_commuters_multi_wave_ipw,
#              
#              make_data_underground_train_multi_wave_ipw(data = data_underground_train_commuters_multi_wave,
#                                                         predictors = c("sex", 
#                                                                        "ethnicity", 
#                                                                        "tenure", 
#                                                                        "distance_to_work", 
#                                                                        "long_term_illness", 
#                                                                        "car_access", 
#                                                                        "econ_activity",
#                                                                        "social_class", 
#                                                                        "marital_status", 
#                                                                        "pm25_a_mid",
#                                                                        "age"),
#                                                         method = "glmnet",
#                                                         family = "binomial")
#              ),
#   
#   # Estimate IPW for 1991 underground vs. train cohort 
#   tar_target(data_underground_train_commuters_1991_ipw, 
#              estimate_inverse_probability_weights(
#                data = data_underground_train_commuters_1991,
#                id_var = "coreno",
#                exposure_var = "underground", 
#                predictors = c("sex", 
#                               "ethnicity", 
#                               "tenure", 
#                               "distance_to_work", 
#                               "long_term_illness", 
#                               "car_access", 
#                               "econ_activity",
#                               "social_class", 
#                               "marital_status", 
#                               "pm25_a_mid",
#                               "age"), 
#                n_folds = 5, 
#                stabilise_ipw = FALSE)
#              ),
# 
#   ### Stratify underground vs. train data by sex and estimate IPW within strata
#   tar_target(data_underground_train_commuters_1991_male_ipw,
#              estimate_inverse_probability_weights(
#                data = data_underground_train_commuters_1991_male, 
#                id_var = "coreno",
#                exposure_var = "underground", 
#                predictors = c("ethnicity", 
#                               "tenure", 
#                               "distance_to_work", 
#                               "long_term_illness", 
#                               "car_access", 
#                               "econ_activity",
#                               "social_class", 
#                               "marital_status", 
#                               "pm25_a_mid",
#                               "age"), 
#                n_folds = 5, 
#                stabilise_ipw = FALSE)
#              ),
# 
#   tar_target(data_underground_train_commuters_1991_female_ipw,
#              estimate_inverse_probability_weights(
#                data = data_underground_train_commuters_1991_female, 
#                id_var = "coreno",
#                exposure_var = "underground", 
#                predictors = c("ethnicity", 
#                               "tenure", 
#                               "distance_to_work", 
#                               "long_term_illness", 
#                               "car_access", 
#                               "econ_activity",
#                               "social_class", 
#                               "marital_status", 
#                               "pm25_a_mid",
#                               "age"), 
#                n_folds = 5,   
#                stabilise_ipw = FALSE)
#   ),
# 
#   ### Stratify multi wave tube vs. train data and estimate IPW
#   tar_target(data_underground_train_commuters_multi_wave_male_ipw,
#              
#              make_data_underground_train_multi_wave_ipw(
#                data = data_underground_train_commuters_multi_wave_male,
#                                                         predictors = c("ethnicity", 
#                                                                        "tenure", 
#                                                                        "distance_to_work", 
#                                                                        "long_term_illness", 
#                                                                        "car_access", 
#                                                                        "econ_activity",
#                                                                        "social_class", 
#                                                                        "marital_status", 
#                                                                        "pm25_a_mid",
#                                                                        "age"),
#                                                         method = "glmnet",
#                                                         family = "binomial")
#   ),
# 
#   tar_target(data_underground_train_commuters_multi_wave_female_ipw,
#              
#              make_data_underground_train_multi_wave_ipw(
#                data = data_underground_train_commuters_multi_wave_female,
#                predictors = c("ethnicity", 
#                               "tenure", 
#                               "distance_to_work", 
#                               "long_term_illness", 
#                               "car_access", 
#                               "econ_activity",
#                               "social_class", 
#                               "marital_status", 
#                               "pm25_a_mid",
#                               "age"),
#                method = "glmnet",
#                family = "binomial")
#   ),
#   
#   #####################################################################################################
#   ### GENERATE BOOTSTRAP REPLICATES OF MAIN ANALYSIS DATASETS 
#   ######################################################################################################
# 
#   ### We do 1000 replicates
#   ### Maps tar_rep to vector of dataset names to bootstrap (given in _targets preamble)
#   ### and returns bootstrapped datasets
# 
# tar_rep(
#   boot_data_underground_commuters_1991,
#   bootstrap_sample(data_underground_commuters_1991),
#   batches = 25,
#   reps = 40
# ),
# 
#   tar_rep(
#     boot_data_underground_commuters_multi_wave,
#     bootstrap_sample(data_underground_commuters_multi_wave),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_commuters_1991_male,
#     bootstrap_sample(data_underground_commuters_1991_male),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_commuters_1991_female,
#     bootstrap_sample(data_underground_commuters_1991_female),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_commuters_multi_wave_male,
#     bootstrap_sample(data_underground_commuters_multi_wave_male),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_commuters_multi_wave_female,
#     bootstrap_sample(data_underground_commuters_multi_wave_female),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_1991,
#     bootstrap_sample(data_underground_train_commuters_1991),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_multi_wave,
#     bootstrap_sample(data_underground_train_commuters_multi_wave),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_1991_male,
#     bootstrap_sample(data_underground_train_commuters_1991_male),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_1991_female,
#     bootstrap_sample(data_underground_train_commuters_1991_female),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_multi_wave_male,
#     bootstrap_sample(data_underground_train_commuters_multi_wave_male),
#     batches = 25,
#     reps = 40
#   ),
#   
#   tar_rep(
#     boot_data_underground_train_commuters_multi_wave_female,
#     bootstrap_sample(data_underground_train_commuters_multi_wave_female),
#     batches = 25,
#     reps = 40
#   ),
# 
#   ##################################################################################################################################
#   ### GET IPW FOR BOOTSTRAP REPLICATES OF ANALYSIS COHORTS #########################################################################
#   ##################################################################################################################################
# 
#   # Tube vs. train 1991
#   tar_rep2(boot_data_underground_train_commuters_1991_ipw,
# 
#              estimate_inverse_probability_weights(
# 
#                data = boot_data_underground_train_commuters_1991,
#                id_var = "coreno",
#                exposure_var = "underground",
#                predictors = c("sex",
#                "ethnicity",
#                "tenure",
#                "distance_to_work",
#                "long_term_illness",
#                "car_access",
#                "econ_activity",
#                "social_class",
#                "marital_status",
#                "pm25_a_mid",
#                "age"),
#                n_folds = 5,
#                stabilise_ipw = FALSE),
#              boot_data_underground_train_commuters_1991
#              ),
# 
#   # Tube vs. train multi-wave
#   tar_rep2(boot_data_underground_train_commuters_multi_wave_ipw,
# 
#              make_data_underground_train_multi_wave_ipw(data = boot_data_underground_train_commuters_multi_wave,
#                                                                            predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "tenure",
#                                                                                           "distance_to_work",
#                                                                                           "long_term_illness",
#                                                                                           "car_access",
#                                                                                           "econ_activity",
#                                                                                           "social_class",
#                                                                                           "marital_status",
#                                                                                           "pm25_a_mid",
#                                                                                           "age"),
#                                                                            method = "glmnet",
#                                                                            parallelise = FALSE,
#                                                                             family = "binomial"),
#            boot_data_underground_train_commuters_multi_wave
#   ),
# 
# # Tube vs. train 1991 male
# tar_rep2(boot_data_underground_train_commuters_1991_male_ipw,
#          
#          estimate_inverse_probability_weights(
#            
#            data = boot_data_underground_train_commuters_1991_male,
#            id_var = "coreno",
#            exposure_var = "underground",
#            predictors = c("sex",
#                           "ethnicity",
#                           "tenure",
#                           "distance_to_work",
#                           "long_term_illness",
#                           "car_access",
#                           "econ_activity",
#                           "social_class",
#                           "marital_status",
#                           "pm25_a_mid",
#                           "age"),
#            n_folds = 5,
#            stabilise_ipw = FALSE),
#          boot_data_underground_train_commuters_1991_male
# ),
# 
# # Tube vs. train 1991
# tar_rep2(boot_data_underground_train_commuters_1991_female_ipw,
#          
#          estimate_inverse_probability_weights(
#            
#            data = boot_data_underground_train_commuters_1991_female,
#            id_var = "coreno",
#            exposure_var = "underground",
#            predictors = c("sex",
#                           "ethnicity",
#                           "tenure",
#                           "distance_to_work",
#                           "long_term_illness",
#                           "car_access",
#                           "econ_activity",
#                           "social_class",
#                           "marital_status",
#                           "pm25_a_mid",
#                           "age"),
#            n_folds = 5,
#            stabilise_ipw = FALSE),
#          boot_data_underground_train_commuters_1991_female
# ),
# 
# # Tube vs. train multi-wave
# tar_rep2(boot_data_underground_train_commuters_multi_wave_male_ipw,
#          
#          make_data_underground_train_multi_wave_ipw(data = boot_data_underground_train_commuters_multi_wave_male,
#                                                     predictors = c("sex",
#                                                                    "ethnicity",
#                                                                    "tenure",
#                                                                    "distance_to_work",
#                                                                    "long_term_illness",
#                                                                    "car_access",
#                                                                    "econ_activity",
#                                                                    "social_class",
#                                                                    "marital_status",
#                                                                    "pm25_a_mid",
#                                                                    "age"),
#                                                     method = "glmnet",
#                                                     parallelise = FALSE,
#                                                     family = "binomial"),
#          boot_data_underground_train_commuters_multi_wave_male
# ),
# 
# # Tube vs. train multi-wave
# tar_rep2(boot_data_underground_train_commuters_multi_wave_female_ipw,
#          
#          make_data_underground_train_multi_wave_ipw(data = boot_data_underground_train_commuters_multi_wave_female,
#                                                     predictors = c("sex",
#                                                                    "ethnicity",
#                                                                    "tenure",
#                                                                    "distance_to_work",
#                                                                    "long_term_illness",
#                                                                    "car_access",
#                                                                    "econ_activity",
#                                                                    "social_class",
#                                                                    "marital_status",
#                                                                    "pm25_a_mid",
#                                                                    "age"),
#                                                     method = "glmnet",
#                                                     parallelise = FALSE,
#                                                     family = "binomial"),
#          boot_data_underground_train_commuters_multi_wave_female
# ),
#  
#   ################################################################################################################################
#   ### DIAGNOSTICS FROM IPW ESTIMATION ############################################################################################
#   ################################################################################################################################
 
  ### Tube vs. train, 1991

  # 'Love' plot of covariate balance in unweighted/weighted sample
tar_target(love_plot_data_underground_train_commuters_1991_ipw,

           (love.plot(underground ~ sex + ethnicity + tenure + distance_to_work +
                        long_term_illness + car_access + econ_activity
                      + social_class + marital_status + pm25_a_mid + age + imd_quintile,
                      data = data_underground_train_commuters_1991_lmtp_ipw,
                      treat = data_underground_train_commuters_1991_lmtp_ipw$underground,
                      weights = data_underground_train_commuters_1991_lmtp_ipw$ipw,
                      estimand = "ATT",
                      s.d.denom = "treated",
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
                                    "distance_to_work_0-4km" = "Distance to work: 0-4km",
                                    "distance_to_work_5-9km" = "5-9km",
                                    "distance_to_work_10-19km" = "10-19km",
                                    "distance_to_work_20-29km" = "20-29km",
                                    "distance_to_work_>30km" = ">30km",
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
                                    "marital_status_Single" = "Marital status: Single",
                                    "marital_status_Married/civil partnership" = "Married/civil partnership",
                                    "marital_status_Divorced/separated" = "Divorced/separated",
                                    "marital_status_Widowed/surviving partner" = "Widowed/surviving partner",
                                    "pm25_a_mid" = "Ambient PM2.5",
                                    "age" = "Age",
                                    "imd_quintile_1" = "IMD quintile 1",
                                    "imd_quintile_2" = "IMD quintile 2",
                                    "imd_quintile_3" = "IMD quintile 3",
                                    "imd_quintile_4" = "IMD quintile 4",
                                    "imd_quintile_5" = "IMD quintile 5"),
                      sample.names = c("Unweighted", "Weighted")) +
              
              scale_y_discrete(labels = function(x) as.expression(lapply(x, function(l)
                if (identical(l, "Ambient PM2.5")) quote("Ambient PM"[2.5]) else l))) +

              scale_colour_manual(values = cbb_palette) +

              plot_opts +

              theme(legend.position = "bottom",
                    legend.text = element_text(size = 12)) +
              ggtitle(NULL)) %>%

             ggsave("For publication/Supplementary/figure_6.png", ., width = 180, units = "mm", dpi = 700, bg = "white"),
           deployment = "main"
),

    # Make plot comparing true vs. shifted exposure density in underground cohort
    tar_target(plot_density_exposure_shifted_vs_true_underground,
               
               data_underground_train_commuters_1991_continuous_exposure %>% dplyr::mutate(q_lo = ave(cumulative_pm25_tfl, distance_to_work, FUN = function(x) quantile(x, 0.05, na.rm = T)), 
                                                                 cumulative_pm25_tfl_Observed = cumulative_pm25_tfl * 0.012,  
                                                                 cumulative_pm25_tfl_Shifted = if_else(cumulative_pm25_tfl * 0.7 > q_lo, cumulative_pm25_tfl * 0.7 * 0.012, cumulative_pm25_tfl * 0.012)) %>%
                 
                 select(cumulative_pm25_tfl_Observed, cumulative_pm25_tfl_Shifted) %>%
                 
                 tidyr::pivot_longer(everything(), names_prefix = "cumulative_pm25_tfl_") %>%
                 
                 ggplot() +
                 
                 geom_density(aes(x = value, group = name, colour = name, fill = name), alpha = 0.2) +
                 
                 plot_opts +
                 
                 scale_fill_manual(values = cbb_palette) +
                 
                 
                 scale_colour_manual(values = cbb_palette) +
                 
                 labs(y = "Density",
                      x = expression(bold(Inhaled~PM[2.5]~dose~"("*mu*"g)"))) + 
                 
                 theme(legend.title = element_blank())
               ),

tar_target(patchwork_diagnostics_underground_cohort,
           
           (make_patchwork_plot(list = list(plot_density_exposure_shifted_vs_true_underground,
                                           plot_hist_density_ratios_underground_static),
                               ncol = 1)) %>%
             ggsave("For publication/Supplementary/figure_7.png", ., width = 180, units = "mm", dpi = 700, bg = "white")
           ),
# 
#   ######################################################################################################################################
#   ### MAKE SUMMARY TABLES ##############################################################################################################
#   ######################################################################################################################################
# 
#   # Descriptive stats by commute mode - 1991
  tar_target(tbl_descriptives_by_commute_mode_1991, data_underground_train_commuters_1991 %>%
               
               dplyr::mutate(dead_at_censor = as.factor(dead_at_censor),
                             plausible_dead_at_censor = as.factor(plausible_dead_at_censor),
                             cancer_at_censor = as.factor(cancer_at_censor),
                             plausible_cancer_at_censor = as.factor(plausible_cancer_at_censor),
                             imd_quintile = as.numeric(imd_quintile),
                             cumulative_pm25_tfl = 0.012*cumulative_pm25_tfl) %>%

               tbl_summary(include = c(age,
                                       sex,
                                       ethnicity,
                                       tenure,
                                       distance_to_work,
                                       long_term_illness,
                                       car_access,
                                       econ_activity,
                                       social_class,
                                       imd_quintile,
                                       marital_status,
                                       pm25_a_mid,
                                       pm25_tfl_mid,
                                       time_tfl_mid,
                                       cumulative_pm25_tfl,
                                       dead_at_censor,
                                       plausible_dead_at_censor,
                                       cancer_at_censor,
                                       plausible_cancer_at_censor),

                           label = list(age = "Age",
                                        sex = "Sex",
                                        ethnicity = "Ethnicity",
                                        tenure = "Tenure",
                                        distance_to_work = "Distance to work",
                                        long_term_illness = "Long term illness",
                                        car_access = "Car access",
                                        econ_activity = "Economic activity",
                                        social_class = "Social class",
                                        imd_quintile = "IMD quintile",
                                        marital_status = "Marital status",
                                        pm25_a_mid = "Estimated ambient PM2.5",
                                        pm25_tfl_mid = "Estimated average TfL PM2.5 exposure",
                                        time_tfl_mid = "Estimated travel time on TfL (seconds)",
                                        cumulative_pm25_tfl = "Estimated inhaled TfL PM\u2082.\u2085 dosage (\u00b5g)",
                                        dead_at_censor = "Dead at censor",
                                        plausible_dead_at_censor = "Plausible dead at censor",
                                        cancer_at_censor = "Cancer at censor",
                                        plausible_cancer_at_censor = "Plausible cancer at censor"),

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

               tab_header("Descriptive statistics - unweighted underground vs. train cohort") %>%

               gtsave("For publication/Main/Table_1.docx"),
             deployment = "main"
             ),

tar_target(tbl_commute_mode_2001_2011_by_commute_mode_1991,
           
           data_underground_train_commuters_multi_wave %>% 
             
             droplevels() %>% 
             
             dplyr::select(transit_1, transit_11, transit_21) %>% 
             
             dplyr::mutate(across(c(transit_11, transit_21), as.character)) %>% 
             
             tidyr::pivot_longer(c(transit_11, transit_21), names_to = "year", values_to = "transit") %>% 
             
             dplyr::mutate(year = dplyr::recode(year, transit_11 = "2001", transit_21 = "2011"), transit = factor(transit)) %>% 
             
             gtsummary::tbl_strata(strata = transit_1, .tbl_fun = ~ .x %>% 
                                     
                                     gtsummary::tbl_summary(by = year, 
                                                            include = transit, 
                                                            label = list(transit = "Commute mode"),
                                                            missing = "ifany", 
                                                            digits = list(all_categorical() ~ c(0,0))),
                                   header = "**{strata}**")),

tar_target(tbl_descriptives_2001_2011_by_exposure_quintile_1991,
           
           data_underground_train_commuters_multi_wave_continuous_exposure %>% 
             
             droplevels() %>% 
             
             dplyr::mutate(exposure_quintile = ntile(cumulative_pm25_tfl_1, 5)) %>% 
             
             dplyr::select(exposure_quintile, underground_train_commuter_6, underground_train_commuter_11, 
                           econ_activity_6, econ_activity_11, long_term_illness_6, long_term_illness_11) %>% 
             
             tidyr::pivot_longer(-exposure_quintile, names_to = c(".value", "year"), names_pattern = "(.*)_(6|11)$") %>% 
             
             dplyr::mutate(year = dplyr::case_match(year, "6" ~ "2001", "11" ~ "2011")) %>% 
             
             tbl_strata(strata = exposure_quintile, .tbl_fun = ~ .x %>% 
                          
                          tbl_summary(by = year, include = -year, 
                                      label = list(underground_train_commuter = "Underground/train commuter", 
                                                   econ_activity = "Economic activity", 
                                                   long_term_illness = "Long-term illness"),
                                      digits = list(all_categorical() ~ c(0,0))), 
                        header = "**{strata}**")),
# 
#   # Weighted summary table of covariates
#   tar_target(tbl_descriptives_weighted_by_commute_mode_1991,
# 
#                svydesign(ids = ~1,
#                          data = data_underground_train_commuters_1991_ipw,
#                          weights = ~ipw) %>%
# 
#                tbl_svysummary(include = c(age,
#                                        sex,
#                                        ethnicity,
#                                        tenure,
#                                        distance_to_work,
#                                        long_term_illness,
#                                        car_access,
#                                        econ_activity,
#                                        social_class,
#                                        marital_status),
# 
#                            label = list(age = "Age",
#                                         sex = "Sex",
#                                         ethnicity = "Ethnicity",
#                                         tenure = "Tenure",
#                                         distance_to_work = "Distance to work",
#                                         long_term_illness = "Long term illness",
#                                         car_access = "Car access",
#                                         econ_activity = "Economic activity",
#                                         social_class = "Social class",
#                                         marital_status = "Marital status",
#                                         pm25_a_mid = "Estimated ambient PM2.5"),
# 
#                            missing = "ifany",
#                            digits = list(all_categorical() ~ c(0, 0)),
#                            by = "transit",
#                            statistic = list(
#                              all_continuous() ~ "{mean}",
#                              all_categorical() ~ "{n} ({p}%)"
#                            )
#                ) %>%
# 
#                modify_spanning_header(all_stat_cols() ~ "**Commute mode in 1991**") %>%
# 
#                modify_table_body(~ .x %>%
#                                    mutate(
#                                      across(starts_with("stat_"), ~ censor_n(.x, cutoff = 10))
#                                    )) %>%
# 
#                modify_header(all_stat_cols() ~ "**{level}**") %>%
# 
#                as_gt() %>%
# 
#                tab_header("Descriptive statistics - weighted underground vs. train cohort") %>%
# 
#                gtsave("For publication/Supplementary/Table_4.docx"),
#              deployment = "main"
# 
#              ),
# 
#   # Summary table of covariates by commute average PM2.5 exposure quintile, 1991
  tar_target(tbl_descriptives_by_pm25_bin_1991, data_underground_train_commuters_1991_continuous_exposure %>%

               # Generate cumulative PM2.5 exposure quintiles for table
               dplyr::mutate(cumulative_pm25_tfl_quintile = ntile(cumulative_pm25_tfl, 5),
                             imd_quintile = as.numeric(imd_quintile),
                             cumulative_pm25_tfl = 0.012*cumulative_pm25_tfl) %>%

               tbl_summary(include = c(age,
                                       sex,
                                       ethnicity,
                                       tenure,
                                       distance_to_work,
                                       long_term_illness,
                                       car_access,
                                       econ_activity,
                                       social_class,
                                       imd_quintile,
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
                                        imd_quintile = "IMD quintile",
                                        marital_status = "Marital status",
                                        pm25_a_mid = "Estimated ambient PM2.5",
                                        pm25_tfl_mid = "Estimated average TfL PM2.5 exposure",
                                        time_tfl_mid = "Estimated travel time on TfL (seconds)",
                                        cumulative_pm25_tfl = "Estimated inhaled TfL PM\u2082.\u2085 dosage (\u00b5g)"),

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

               modify_spanning_header(all_stat_cols() ~ "**TfL PM2.5 dosage quintile**") %>%

               modify_header(all_stat_cols() ~ "**{level}**") %>%

               as_gt() %>%

               tab_header("Descriptive statistics - Underground cohort") %>%

               gtsave("For publication/Main/Table_2.docx"),
             format = "file",
             deployment = "main"
             ),

###########################################################################################################
### MISC STUFF ############################################################################################
###########################################################################################################

### Underground vs. train - glm survival curves by age quintile
# tar_target(results_lmtp_mortality_underground_vs_train_static_quintile_1,
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 1,
#                                             marital_status != "Widowed/surviving partner",
#                                             marital_status != "Divorced/separated",
#                                             econ_activity != "Other active",
#                                             distance_to_work != ">30km"),
#                                    trt = "underground",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex",
#                                                 "ethnicity",
#                                                 "tenure",
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access",
#                                                 "econ_activity",
#                                                 "social_class",
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL, 
#                                                      static_binary_off),
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                                         "SL.glm",
#                                                         "SL.glmnet",
#                                                         "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_vs_train_static_quintile_2,
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 2,
#                                             marital_status != "Widowed/surviving partner"),
#                                    trt = "underground",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex",
#                                                 "ethnicity",
#                                                 "tenure",
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access",
#                                                 "econ_activity",
#                                                 "social_class",
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL, 
#                                                      static_binary_off),
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_vs_train_static_quintile_3,
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 3,
#                                             marital_status != "Widowed/surviving partner",
#                                             econ_activity != "Other active",
#                                             econ_activity != "Student"),
#                                    trt = "underground",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex",
#                                                 "ethnicity",
#                                                 "tenure",
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access",
#                                                 "econ_activity",
#                                                 "social_class",
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL, 
#                                                      static_binary_off),
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_vs_train_static_quintile_4,
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 4,
#                                             econ_activity != "Student"),
#                                    trt = "underground",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex",
#                                                 "ethnicity",
#                                                 "tenure",
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access",
#                                                 "econ_activity",
#                                                 "social_class",
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL, 
#                                                      static_binary_off),
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_vs_train_static_quintile_5,
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 5,
#                                             econ_activity != "Student"),
#                                    trt = "underground",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex",
#                                                 "ethnicity",
#                                                 "tenure",
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access",
#                                                 "econ_activity",
#                                                 "social_class",
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL, 
#                                                      static_binary_off),
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),

# tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_1,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_1,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              ggtitle("Survival probability") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_2,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_2,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_3,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_3,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_4,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_4,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_5,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_5,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_1,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_1,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ggtitle("Survival probability difference") +
#              ylim(-0.1,0.1) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank())
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_2,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_2,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.1,0.1) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank())
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_3,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_3,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.1,0.1) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank())
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_4,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_4,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.1,0.1) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank())
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_5,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_vs_train_static_quintile_5,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.1,0.1) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank())
# ),
# 
# tar_target(patchwork_survival_curves_lmtp_main_underground_vs_train_quintiles,
#            
#            make_patchwork_plot(list = list(plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_1,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_1,
#                                            plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_2,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_2,
#                                            plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_3,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_3,
#                                            plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_4,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_4,
#                                            plot_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_5,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_quintile_5),
#                                guides = "collect",
#                                legend_position = "bottom",
#                                ncol = 2)
#            ),

### Underground cohort by quintiles 
# tar_target(results_lmtp_mortality_underground_static_quintile_1, 
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 1,
#                                             econ_activity != "Other active",
#                                             marital_status != "Divorced/separated",
#                                             marital_status != "Widowed/surviving partner",
#                                             distance_to_work != ">30km"),
#                                    trt = "cumulative_pm25_tfl",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex", 
#                                                 "ethnicity",
#                                                 "tenure", 
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access", 
#                                                 "econ_activity",
#                                                 "social_class", 
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL,
#                                                      function(data, trt){
#                                                        a_t <- data[[trt]]
#                                                        dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
#                                                        avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
#                                                        q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
#                                                        shifted <- a_t * 0.7
#                                                        ifelse(shifted > q_lo & avg_exposure_tfl > 20, shifted, a_t)
#                                                      }),
#                                    shift_vars = "pm25_tfl_mid",
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                                         "SL.glm",
#                                                         "SL.glmnet",
#                                                         "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.ranger",
#                                                     "SL.glm",
#                                                     "SL.glmnet",
#                                                     "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_static_quintile_2, 
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 2,
#                                             marital_status != "Divorced/separated",
#                                             marital_status != "Widowed/surviving partner",
#                                             econ_activity != "Student",
#                                             distance_to_work != ">30km"),
#                                    trt = "cumulative_pm25_tfl",
#                                    outcomes = paste0("mortality_", 1:31),
#                                    baseline = c("sex", 
#                                                 "ethnicity",
#                                                 "tenure", 
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access", 
#                                                 "econ_activity",
#                                                 "social_class", 
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:31),
#                                    list_shift = list(NULL,
#                                                      function(data, trt){
#                                                        a_t <- data[[trt]]
#                                                        dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
#                                                        avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
#                                                        q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
#                                                        shifted <- a_t * 0.7
#                                                        ifelse(shifted > q_lo & avg_exposure_tfl > 20, shifted, a_t)
#                                                      }),
#                                    shift_vars = "pm25_tfl_mid",
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_static_quintile_3, 
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 3,
#                                             marital_status != "Divorced/separated",
#                                             marital_status != "Widowed/surviving partner",
#                                             econ_activity != "Other active",
#                                             econ_activity != "Student",
#                                             distance_to_work != ">30km",
#                                             tenure != "Other"),
#                                    trt = "cumulative_pm25_tfl",
#                                    outcomes = paste0("mortality_", 1:15),
#                                    baseline = c("sex", 
#                                                 "ethnicity",
#                                                 "tenure", 
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access", 
#                                                 "econ_activity",
#                                                 "social_class", 
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:15),
#                                    list_shift = list(NULL,
#                                                      function(data, trt){
#                                                        a_t <- data[[trt]]
#                                                        dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
#                                                        avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
#                                                        q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
#                                                        shifted <- a_t * 0.7
#                                                        ifelse(shifted > q_lo & avg_exposure_tfl > 20, shifted, a_t)
#                                                      }),
#                                    shift_vars = "pm25_tfl_mid",
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_static_quintile_4, 
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 4,
#                                             marital_status != "Widowed/surviving partner",
#                                             econ_activity != "Other active",
#                                             econ_activity != "Student",
#                                             distance_to_work != ">30km"),
#                                    trt = "cumulative_pm25_tfl",
#                                    outcomes = paste0("mortality_", 1:15),
#                                    baseline = c("sex", 
#                                                 "ethnicity",
#                                                 "tenure", 
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access", 
#                                                 "econ_activity",
#                                                 "social_class", 
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:15),
#                                    list_shift = list(NULL,
#                                                      function(data, trt){
#                                                        a_t <- data[[trt]]
#                                                        dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
#                                                        avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
#                                                        q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
#                                                        shifted <- a_t * 0.7
#                                                        ifelse(shifted > q_lo & avg_exposure_tfl > 20, shifted, a_t)
#                                                      }),
#                                    shift_vars = "pm25_tfl_mid",
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    folds = 5)),
# 
# tar_target(results_lmtp_mortality_underground_static_quintile_5, 
#            
#            get_survival_curve_lmtp(data_underground_train_commuters_1991_continuous_exposure_lmtp %>%
#                                      mutate(age_quintile = ntile(age, 5)) %>%
#                                      filter(age_quintile == 5,
#                                             marital_status != "Widowed/surviving partner",
#                                             econ_activity != "Other active",
#                                             econ_activity != "Student",
#                                             distance_to_work != ">30km",
#                                             tenure != "Other",
#                                             ethnicity != "Mixed"),
#                                    trt = "cumulative_pm25_tfl",
#                                    outcomes = paste0("mortality_", 1:15),
#                                    baseline = c("sex", 
#                                                 "ethnicity",
#                                                 "tenure", 
#                                                 "distance_to_work",
#                                                 "long_term_illness",
#                                                 "car_access", 
#                                                 "econ_activity",
#                                                 "social_class", 
#                                                 "marital_status",
#                                                 "pm25_a_mid",
#                                                 "age",
#                                                 "imd_quintile"),
#                                    cens = paste0("cens_mortality_", 1:15),
#                                    list_shift = list(NULL,
#                                                      function(data, trt){
#                                                        a_t <- data[[trt]]
#                                                        dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
#                                                        avg_exposure_tfl <- data[[sub("cumulative_pm25_tfl", "pm25_tfl_mid", trt)]]
#                                                        q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
#                                                        shifted <- a_t * 0.7
#                                                        ifelse(shifted > q_lo & avg_exposure_tfl > 20, shifted, a_t)
#                                                      }),
#                                    shift_vars = "pm25_tfl_mid",
#                                    estimator = "lmtp_tmle",
#                                    learners_outcome = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    learners_trt = c("SL.ranger",
#                                      "SL.glm",
#                                      "SL.glmnet",
#                                      "SL.mean"
#                                    ),
#                                    folds = 5)),

# tar_target(plot_survival_curve_lmtp_mortality_underground_static_quintile_1,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_static_quintile_1,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              ggtitle("Survival probability") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_static_quintile_2,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_static_quintile_2,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_static_quintile_3,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_static_quintile_3,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_static_quintile_4,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_static_quintile_4,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_survival_curve_lmtp_mortality_underground_static_quintile_5,
#            
#            make_plot_survival_curve(results = results_lmtp_mortality_underground_static_quintile_5,
#                                     time_var = time,
#                                     outcome_var = estimate,
#                                     group_var = mtp_id,
#                                     conf_low_var = conf.low,
#                                     conf_high_var = conf.high,
#                                     mtp_labels = c("1" = "Observed",
#                                                    "2" = "Train")) +
#              labs(x = "",
#                   y = "") +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              ylim(0.5,1) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_1,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_static_quintile_1,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ggtitle("Survival probability difference") +
#              ylim(-0.025,0.025) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_2,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_static_quintile_2,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.025,0.025) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_3,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_static_quintile_3,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.025,0.025) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_4,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_static_quintile_4,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.025,0.025) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              xlim(0,15)
# ),
# 
# tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_5,
#            
#            make_plot_diff_survival_curve(results = results_lmtp_mortality_underground_static_quintile_5,
#                                          time_var = time,
#                                          outcome_var = estimate,
#                                          conf_low_var = conf.low,
#                                          conf_high_var = conf.high) +
#              labs(y = "",
#                   x = "") +
#              ylim(-0.025,0.025) +
#              theme(axis.title.x = element_blank(),
#                    axis.text.x = element_blank(),
#                    axis.ticks.x = element_blank()) +
#              xlim(0,15)
# ),
# 
# tar_target(patchwork_survival_curves_lmtp_main_underground_quintiles,
#            
#            make_patchwork_plot(list = list(plot_survival_curve_lmtp_mortality_underground_static_quintile_1,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_1,
#                                            plot_survival_curve_lmtp_mortality_underground_static_quintile_2,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_2,
#                                            plot_survival_curve_lmtp_mortality_underground_static_quintile_3,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_3,
#                                            plot_survival_curve_lmtp_mortality_underground_static_quintile_4,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_4,
#                                            plot_survival_curve_lmtp_mortality_underground_static_quintile_5,
#                                            plot_diff_survival_curve_lmtp_mortality_underground_static_quintile_5),
#                                guides = "collect",
#                                legend_position = "bottom",
#                                ncol = 2)
# ),

# 
#   tar_target(
#     tab_results_cause_specific,
# 
#     tbl_results_cause_specific %>%
#       dplyr::mutate(estimate_ci = sprintf("%.2f\n(%.2f, %.2f)",
#                                    point_estimate,
#                                    ci_lower_bound,
#                                    ci_upper_bound)) %>%
# 
#       dplyr::mutate(cause = factor(cause, levels = unique(cause)),
#              type = factor(type, levels = unique(type))) %>%
# 
#       dplyr::select(method, cause, type, estimate_ci) %>%
# 
#       unite("cause_type", cause, type, sep = " | ") %>%
# 
#       pivot_wider(names_from = cause_type, values_from = estimate_ci) %>%
# 
#       dplyr::select(method, 'Respiratory | Static',
#              `Respiratory | Multi-wave`,
#              'Cardiovascular | Static',
#              `Cardiovascular | Multi-wave`,
#              'Neurological | Static',
#              `Neurological | Multi-wave`) %>%
# 
#       gt(rowname_col = "method") %>%
# 
#       tab_spanner_delim(delim = "|") %>%
# 
#       fmt_markdown(columns = everything()) %>%
# 
#       tab_style(style = cell_text(align = "center"), locations = cells_body()) %>%
# 
#       gtsave("For publication/Supplementary/Table_3.docx"),
#     format = "file",
#     deployment = "main"
#   ),
# 
# ##############################################################################################################################################
# ### ESTIMATION OF UNWEIGHTED + IP WEIGHTED SURVIVAL CURVES - MAIN DATASETS ###################################################################
# ##############################################################################################################################################
# 
# tar_target(main_results_bootstrap_survival_curve_mortality_tube_vs_train_1991,
# 
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2) |>
# 
#            dplyr::mutate(survival_prob_difference_final_period = {
#              final_1 <- slice_max(filter(pick(everything()), underground == 1), t, n = 1, with_ties = FALSE)$survival_prob
#              final_0 <- slice_max(filter(pick(everything()), underground == 0), t, n = 1, with_ties = FALSE)$survival_prob
#            })
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_male,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_male_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Male", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2))
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_female,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_female_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Female", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2))
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_male,
#                      main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_female)
# ),
# 
# # Plausible mortality outcomes ------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = plausible_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2) 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = plausible_dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2) 
# ),
# 
# # Any cancer outcomes ------------------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2) 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_male,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_male_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Male", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2))
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_female,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_female_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Female", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2))
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_male,
#                      main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_female)
# ),
# 
# # Plausible cancer outcomes ----------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_plausible_cancer_censor,
#                                       event_var = plausible_cancer_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 5) 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_plausible_cancer_censor,
#                                       event_var = plausible_cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 5)
# ),
# 
# ##############################################################################################################################################
# ### ESTIMATION OF UNWEIGHTED + IP WEIGHTED SURVIVAL CURVES - BOOTSTRAP DATASETS ##############################################################
# ##############################################################################################################################################
#    
# ### Non-parametric survival curves for mortality outcomes ------------------------------------------------------------------------------------
# 
#   tar_rep2(boot_results_bootstrap_survival_curve_mortality_tube_vs_train_1991,
#            
#            nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                         time_var = time_at_death_censor,
#                                         event_var = dead_at_censor,
#                                         exposure_var = underground,
#                                         t_start = 0,
#                                         t_end = 30,
#                                         weighted = FALSE,
#                                         aggregate_across_years = TRUE,
#                                         n_years_to_aggregate = 2),
#            boot_data_underground_train_commuters_1991_ipw
#            ),
# 
#   tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991,
#            
#            nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                         time_var = time_at_death_censor,
#                                         event_var = dead_at_censor,
#                                         exposure_var = underground,
#                                         ipw_var = ipw,
#                                         t_start = 0,
#                                         t_end = 30,
#                                         weighted = TRUE,
#                                         aggregate_across_years = TRUE,
#                                         n_years_to_aggregate = 2),
#            boot_data_underground_train_commuters_1991_ipw
#   ),
# 
#   tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_male,
#            
#            nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_male_ipw,
#                                         time_var = time_at_death_censor,
#                                         event_var = dead_at_censor,
#                                         exposure_var = underground,
#                                         ipw_var = ipw,
#                                         t_start = 0,
#                                         t_end = 30,
#                                         weighted = TRUE,
#                                         aggregate_across_years = TRUE,
#                                         n_years_to_aggregate = 4) |> 
#              
#              dplyr::mutate(sex = "Male", 
#                            survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2)),
#            boot_data_underground_train_commuters_1991_male_ipw
#            ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_female,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_female_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Female", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2)),
#          boot_data_underground_train_commuters_1991_female_ipw
# ),
# 
# tar_target(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_male,
#                      boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_female)
#            ),
# 
#   # Plausible mortality outcomes ------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = plausible_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = plausible_dead_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# # Any cancer outcomes ------------------------------------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_male,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_male_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Male", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2)),
#          boot_data_underground_train_commuters_1991_male_ipw
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_female,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_female_ipw,
#                                       time_var = time_at_cancer_censor,
#                                       event_var = cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 4) |> 
#            
#            dplyr::mutate(sex = "Female", 
#                          survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2)),
#          boot_data_underground_train_commuters_1991_female_ipw
# ),
# 
# tar_target(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_male,
#                      boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_female)
# ),
# 
# # Plausible cancer outcomes ----------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_plausible_cancer_censor,
#                                       event_var = plausible_cancer_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = FALSE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 5),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_plausible_cancer_censor,
#                                       event_var = plausible_cancer_at_censor,
#                                       exposure_var = underground,
#                                       ipw_var = ipw,
#                                       t_start = 0,
#                                       t_end = 24,
#                                       weighted = TRUE,
#                                       aggregate_across_years = TRUE,
#                                       n_years_to_aggregate = 5),
#          boot_data_underground_train_commuters_1991_ipw
# ),
#   ############################################################################################################################
#   ### BIND MAIN + BOOTSTRAP RESULTS TOGETHER #################################################################################
#   ############################################################################################################################
# 
#   tar_target(results_bootstrap_survival_curve_mortality_tube_vs_train_1991,
#              
#              bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_mortality_tube_vs_train_1991, id = 0),
#                        dplyr::mutate(boot_results_bootstrap_survival_curve_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
#              ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# ##########################################################################################################################
# ### G-FORMULA METHODS - MAIN DATASETS ####################################################################################
# ##########################################################################################################################
# 
# # Mortality outcomes -------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_death_censor,
#                                                 event_var = dead_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 30,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 2,
#                                                 family = "binomial"
#          )
# ),
# 
# # Plausible mortality ----------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_death_censor,
#                                                 event_var = plausible_dead_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 30,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 2,
#                                                 family = "binomial"
#          )
# ),
# 
# # Any cancer outcomes -----------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_cancer_censor,
#                                                 event_var = cancer_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 24,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 2,
#                                                 family = "binomial"
#          )
# ),
# 
# # Plausible cancer -----------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_plausible_cancer_censor,
#                                                 event_var = plausible_cancer_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 24,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 5,
#                                                 family = "binomial"
#          )
# ),
# 
# ##########################################################################################################################
# ### G-FORMULA METHODS - BOOTSTRAP DATASETS ###############################################################################
# ##########################################################################################################################
#   
#   
#   # Mortality outcomes -------------------------------------------------------------------------------------------------------
#   tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
#            
#            get_bootstrap_survival_curve_g_formula(data = boot_data_underground_train_commuters_1991_ipw,
#                                                   time_var = time_at_death_censor,
#                                                   event_var = dead_at_censor,
#                                                   treated_var = underground,
#                                                   linear_predictors = c("underground",
#                                                                          "sex",
#                                                                          "ethnicity",
#                                                                          "tenure",
#                                                                          "distance_to_work",
#                                                                          "long_term_illness",
#                                                                          "car_access",
#                                                                          "econ_activity",
#                                                                          "social_class",
#                                                                          "marital_status",
#                                                                          "pm25_a_mid",
#                                                                          "age"),
#                                                   t_start = 0,
#                                                   t_end = 30,
#                                                   parallelise = FALSE,
#                                                   aggregate_across_years = TRUE,
#                                                   n_years_to_aggregate = 2,
#                                                   family = "binomial"
#             ),
#            boot_data_underground_train_commuters_1991_ipw
#            ),
# 
#   # Plausible mortality ----------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = boot_data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_death_censor,
#                                                 event_var = plausible_dead_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 30,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 2,
#                                                 family = "binomial"
#          ),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
#   # Any cancer outcomes -----------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = boot_data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_cancer_censor,
#                                                 event_var = cancer_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 24,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 2,
#                                                 family = "binomial"
#          ),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
#   # Plausible cancer -----------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
#          
#          get_bootstrap_survival_curve_g_formula(data = boot_data_underground_train_commuters_1991_ipw,
#                                                 time_var = time_at_plausible_cancer_censor,
#                                                 event_var = plausible_cancer_at_censor,
#                                                 treated_var = underground,
#                                                 linear_predictors = c("underground",
#                                                                       "sex",
#                                                                       "ethnicity",
#                                                                       "tenure",
#                                                                       "distance_to_work",
#                                                                       "long_term_illness",
#                                                                       "car_access",
#                                                                       "econ_activity",
#                                                                       "social_class",
#                                                                       "marital_status",
#                                                                       "pm25_a_mid",
#                                                                       "age"),
#                                                 t_start = 0,
#                                                 t_end = 24,
#                                                 parallelise = FALSE,
#                                                 aggregate_across_years = TRUE,
#                                                 n_years_to_aggregate = 5,
#                                                 family = "binomial"
#          ),
#          boot_data_underground_train_commuters_1991_ipw
# ),
# 
# ##############################################################################################################################
# ### BIND G-FORMULA RESULTS TOGETHER ##########################################################################################
# ##############################################################################################################################
# 
# tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# ##########################################################################################################################
# ### IPW SURVIVAL CURVES - MULTI-WAVE, MAIN DATASETS ######################################################################
# ##########################################################################################################################
# 
# # Mortality ----------------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2) 
#          ),
# 
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2)),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_male,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_male_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_female,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_female_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_male,
#                      main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_female)),
# 
# # Plausible mortality ------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = plausible_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2) 
#          ),
# 
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = plausible_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2) 
#          ),
# 
# # Cancer ---------------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2) 
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2) 
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_male,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_male_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_female,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_female_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_male,
#                      main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_female)),
# 
# # Plausible cancer ----------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_plausible_cancer_censor,
#                                                  event_var = plausible_cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 5) 
#          ),
# 
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = plausible_cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 5) 
#          ),
# 
# ##########################################################################################################################
# ### IPW SURVIVAL CURVES - MULTI-WAVE, BOOTSTRAP DATASETS #################################################################
# ##########################################################################################################################
# 
#   # Mortality ----------------------------------------------------------------------------------------------------------------
#   tar_rep2(boot_results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
#            
#            nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                    id_var = id,
#                                                    time_var = time_at_death_censor,
#                                                    event_var = dead_at_censor,
#                                                    exposure_var = underground,
#                                                    t_start = 0,
#                                                    t_end = 30,
#                                                    weighted = FALSE,
#                                                    ipw_var = ipw,
#                                                    aggregate_across_years = TRUE,
#                                                    n_years_to_aggregate = 2),
#            boot_data_underground_train_commuters_multi_wave_ipw),
# 
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_male,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_male_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_train_commuters_multi_wave_male_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_female,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_female_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_train_commuters_multi_wave_female_ipw),
# 
# tar_target(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_male,
#                      boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_female)),
# 
#   # Plausible mortality ------------------------------------------------------------------------------------
#   tar_rep2(boot_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = plausible_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = plausible_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
#   # Cancer ---------------------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 2),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_male,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_male_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_train_commuters_multi_wave_male_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_female,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_female_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 4) |>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_train_commuters_multi_wave_female_ipw),
# 
# tar_target(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_male,
#                      boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_female)),
# 
#   # Plausible cancer ----------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_plausible_cancer_censor,
#                                                  event_var = plausible_cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 5),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_cancer_censor,
#                                                  event_var = plausible_cancer_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 24,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = TRUE,
#                                                  n_years_to_aggregate = 5),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# ##############################################################################################################################
# ### BIND IPW MULTI-WAVE RESULTS TOGETHER #####################################################################################
# ##############################################################################################################################
# 
# tar_target(results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
#            ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# ##########################################################################################################################
# ### G-FORMULA METHODS FOR CONTINUOUS EXPOSURE - MAIN DATASETS ############################################################
# ##########################################################################################################################
# 
# ### Static analysis ------------------------------------------------------------------------------------------------------
# # Mortality outcomes -------------------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991_male,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991_female,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_male,
#                      main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_female)),
# 
# # Plausible mortality ----------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = plausible_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)
#          ),
# 
# # Cancer ---------------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991_male,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991_female,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_male,
#                      main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_female)),
# 
# # Plausible cancer ---------------------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = plausible_cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 5)
#          ),
# 
# # ### Sequential analysis --------------------------------------------------------------------------------------------------
# # 
# # Mortality outcomes -------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave_male,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave_female,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_male,
#                      main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_female)),
# 
# # Plausible mortality ------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = plausible_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# # Cancer -------------------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave_male,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male")
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave_female,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female")
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_male,
#                      main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_female)),
# 
# # Plausible cancer ----------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = plausible_cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 5,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# ##########################################################################################################################
# ### G-FORMULA METHODS FOR CONTINUOUS EXPOSURE - BOOTSTRAP DATASETS #######################################################
# ##########################################################################################################################
#  
# ### Static analysis ------------------------------------------------------------------------------------------------------
# # Mortality outcomes -------------------------------------------------------------------------------------------------------
# 
#   tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#            
#            get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                       time_var = time_at_death_censor,
#                                                                       event_var = dead_at_censor,
#                                                                       treated_var = cumulative_pm25_tfl,
#                                                                       linear_predictors = c("sex",
#                                                                                             "ethnicity",
#                                                                                             "age",
#                                                                                             "time_tfl_mid",
#                                                                                             "pm25_a_mid"),
#                                                                       t_start = 0,
#                                                                       t_end = 30,
#                                                                       exposure_scaling_factor = 0.5,
#                                                                       aggregate_across_years = TRUE,
#                                                                       n_years_to_aggregate = 2),
#            boot_data_underground_commuters_1991),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991_male,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_commuters_1991_male),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991_female,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_commuters_1991_female),
# 
# tar_target(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_male,
#                      boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_female)),
# 
# # Plausible mortality ----------------------------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = plausible_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2),
#          boot_data_underground_commuters_1991),
# 
# # Cancer ---------------------------------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2),
#          boot_data_underground_commuters_1991),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991_male,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_commuters_1991_male),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991_female,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 2)|>
#            
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_commuters_1991_female),
# 
# tar_target(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_male,
#                      boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_female)),
# 
# # Plausible cancer ---------------------------------------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_cancer_censor,
#                                                                     event_var = plausible_cancer_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 24,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = TRUE,
#                                                                     n_years_to_aggregate = 5),
#          boot_data_underground_commuters_1991),
#  
#   # ### Sequential analysis --------------------------------------------------------------------------------------------------
#   # 
#   # Mortality outcomes -------------------------------------------------------------------------------------------------------
#   tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
# 
#            get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                  time_var = time_at_death_censor,
#                                                                                  event_var = dead_at_censor,
#                                                                                  treated_var = cumulative_pm25_tfl,
#                                                                                  fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                  time_varying_predictors = c("time_tfl_mid",
#                                                                                                              "pm25_a_mid"),
#                                                                                  t_start = 0,
#                                                                                  t_end = 30,
#                                                                                  parallelise = FALSE,
#                                                                                  censor_counts_threshold = 10,
#                                                                                  aggregate_across_years = TRUE,
#                                                                                  n_years_to_aggregate = 2,
#                                                                                  exposure_scaling_factor = 0.5,
#                                                                                  family = "binomial"),
#            boot_data_underground_commuters_multi_wave
#            ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave_male,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_commuters_multi_wave_male
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave_female,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_commuters_multi_wave_female
# ),
# 
# tar_target(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_male,
#                      boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_female)),
#   
#   # Plausible mortality ------------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = plausible_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# # Cancer -------------------------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_male,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave_male,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Male"),
#          boot_data_underground_commuters_multi_wave_male
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_female,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave_female,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 2,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") |>
#            dplyr::mutate(survival_prob_difference_final_period = last(survival_prob) - nth(survival_prob, -2),
#                          sex = "Female"),
#          boot_data_underground_commuters_multi_wave_female
# ),
# 
# tar_target(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_male,
#                      boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_female)),
# 
#   # Plausible cancer ----------------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_cancer_censor,
#                                                                                event_var = plausible_cancer_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 24,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 10,
#                                                                                aggregate_across_years = TRUE,
#                                                                                n_years_to_aggregate = 5,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# ##############################################################################################################################
# ### BIND G-FORMULA CONTINUOUS EXPOSURE RESULTS ###############################################################################
# ##############################################################################################################################
# 
# tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991, id = (tar_batch - 1L) * 40L + tar_rep))
#            ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# ##########################################################################################################################
# ### CAUSE-SPECIFIC ANALYSIS - MAIN DATASETS ##############################################################################
# ##########################################################################################################################
# 
# # Unweighted ---------------------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = respiratory_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = cardio_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = neuro_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = respiratory_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = cardio_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = neuro_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# # ### IPW methods ----------------------------------------------------------------------------------------------------------
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = respiratory_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = cardio_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = neuro_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = respiratory_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = cardio_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = neuro_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0)
#          ),
# 
# 
# # ### G-formula methods ----------------------------------------------------------------------------------------------------
# tar_target(main_results_bootstrap_survival_curve_g_formula_respiratory_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = respiratory_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cardio_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = cardio_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_neuro_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = neuro_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0)
#          ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_respiratory_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = respiratory_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial")
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_cardio_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = cardio_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# tar_target(main_results_bootstrap_survival_curve_g_formula_neuro_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = neuro_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial") 
# ),
# 
# ##########################################################################################################################
# ### CAUSE-SPECIFIC ANALYSIS - BOOTSTRAP DATASETS #########################################################################
# ##########################################################################################################################
# 
#   # Unweighted ---------------------------------------------------------------------------------------------------------------
#   tar_rep2(boot_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991,
#            
#            nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                         time_var = time_at_death_censor,
#                                         event_var = respiratory_dead_at_censor,
#                                         exposure_var = underground,
#                                         t_start = 0,
#                                         t_end = 30,
#                                         weighted = FALSE,
#                                         aggregate_across_years = FALSE,
#                                         n_years_to_aggregate = 0,
#                                         censor_counts_threshold = 0)
#            ,
#            boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = cardio_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0) 
#          ,
#          boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = neuro_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = FALSE,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0) 
#          ,
#          boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = respiratory_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = cardio_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = neuro_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = FALSE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
#   # ### IPW methods ----------------------------------------------------------------------------------------------------------
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = respiratory_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
#          ,
#          boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = cardio_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
#          ,
#          boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991,
#          
#          nonparametric_survival_curve(data = boot_data_underground_train_commuters_1991_ipw,
#                                       time_var = time_at_death_censor,
#                                       event_var = neuro_dead_at_censor,
#                                       exposure_var = underground,
#                                       t_start = 0,
#                                       t_end = 30,
#                                       weighted = TRUE,
#                                       ipw_var = ipw,
#                                       aggregate_across_years = FALSE,
#                                       n_years_to_aggregate = 0,
#                                       censor_counts_threshold = 0)
#          ,
#          boot_data_underground_train_commuters_1991_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = respiratory_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = cardio_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave,
#          
#          nonparametric_survival_curve_multi_wave(data = boot_data_underground_train_commuters_multi_wave_ipw,
#                                                  id_var = id,
#                                                  time_var = time_at_death_censor,
#                                                  event_var = neuro_dead_at_censor,
#                                                  exposure_var = underground,
#                                                  t_start = 0,
#                                                  t_end = 30,
#                                                  weighted = TRUE,
#                                                  ipw_var = ipw,
#                                                  aggregate_across_years = FALSE,
#                                                  n_years_to_aggregate = 0,
#                                                  censor_counts_threshold = 0),
#          boot_data_underground_train_commuters_multi_wave_ipw),
# 
# 
#   # ### G-formula methods ----------------------------------------------------------------------------------------------------
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_respiratory_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = respiratory_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0),
#          boot_data_underground_commuters_1991),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cardio_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = cardio_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0),
#          boot_data_underground_commuters_1991),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_neuro_mortality_tube_continuous_exposure_1991,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula(data = boot_data_underground_commuters_1991,
#                                                                     time_var = time_at_death_censor,
#                                                                     event_var = neuro_dead_at_censor,
#                                                                     treated_var = cumulative_pm25_tfl,
#                                                                     linear_predictors = c("sex",
#                                                                                           "ethnicity",
#                                                                                           "age",
#                                                                                           "time_tfl_mid",
#                                                                                           "pm25_a_mid"),
#                                                                     t_start = 0,
#                                                                     t_end = 30,
#                                                                     exposure_scaling_factor = 0.5,
#                                                                     aggregate_across_years = FALSE,
#                                                                     n_years_to_aggregate = 0,
#                                                                     censor_counts_threshold = 0),
#          boot_data_underground_commuters_1991),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_respiratory_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = respiratory_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_cardio_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = cardio_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# tar_rep2(boot_results_bootstrap_survival_curve_g_formula_neuro_mortality_tube_continuous_exposure_multi_wave,
#          
#          get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(data = boot_data_underground_commuters_multi_wave,
#                                                                                time_var = time_at_death_censor,
#                                                                                event_var = neuro_dead_at_censor,
#                                                                                treated_var = cumulative_pm25_tfl,
#                                                                                fixed_predictors = c("age", "sex", "ethnicity"),
#                                                                                time_varying_predictors = c("time_tfl_mid",
#                                                                                                            "pm25_a_mid"),
#                                                                                t_start = 0,
#                                                                                t_end = 30,
#                                                                                parallelise = FALSE,
#                                                                                censor_counts_threshold = 0,
#                                                                                aggregate_across_years = FALSE,
#                                                                                n_years_to_aggregate = 0,
#                                                                                exposure_scaling_factor = 0.5,
#                                                                                family = "binomial"),
#          boot_data_underground_commuters_multi_wave
# ),
# 
# ###########################################################################################################################
# ### BIND CAUSE-SPECIFIC RESULTS TOGETHER ##################################################################################
# ###########################################################################################################################
# 
# tar_target(results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
#            ),
# 
# tar_target(results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
# 
# tar_target(results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave,
#            
#            bind_rows(dplyr::mutate(main_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave, id = 0),
#                      dplyr::mutate(boot_results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave, id = (tar_batch - 1L) * 40L + tar_rep))
# ),
#   
#   # Create list of results to pass to pmap
#   tar_target(list_data_out_cause_specific,
# 
#            tibble(data = list(results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_respiratory_mortality_tube_vs_train_multi_wave,
#                        results_bootstrap_survival_curve_cardio_mortality_tube_vs_train_multi_wave,
#                        results_bootstrap_survival_curve_neuro_mortality_tube_vs_train_multi_wave,
#                        results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_1991,
#                        results_bootstrap_survival_curve_ipw_respiratory_mortality_tube_vs_train_multi_wave,
#                        results_bootstrap_survival_curve_ipw_cardio_mortality_tube_vs_train_multi_wave,
#                        results_bootstrap_survival_curve_ipw_neuro_mortality_tube_vs_train_multi_wave),
#                   id_var = c(sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id"),
#                              sym("id")),
#                   survival_prob_difference_final_period_var = c(sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period"),
#                              sym("survival_prob_difference_final_period")),
#                   method = c(rep("Unweighted", 6),
#                              rep("IPW", 6)),
#                   cause = c(rep(c("Respiratory",
#                                   "Cardiovascular",
#                                   "Neurological"), 4)))
#   ),
# 
#   tar_target(tbl_results_cause_specific, pmap(list_data_out_cause_specific,
#                                               get_survival_prob_point_estimate_conf_int_cause_specific) %>%
# 
#                bind_rows() %>%
# 
#                # Convert to percentages
#                dplyr::mutate(across(where(is.numeric), ~ . * 100)) %>%
# 
#                # Add in type - static or multi-wave
#                dplyr::mutate(type = c(rep(c(rep("Static", 3), rep("Multi-wave", 3)), 2)))
#              ),
# 
#   # ##########################################################################################################################
#   # ### ROBUSTNESS CHECKS ####################################################################################################
#   # ##########################################################################################################################
#   # 
#   # ### Tube vs. train cohort ################################################################################################
#   # 
#   # # 1. Estimate IPW with leave-one-out (LOO) covariates
#   # tar_target(robustness_survival_prob_difference_final_period_alternate_ipw, get_survival_prob_difference_final_period_alternative_ipw(list_data_bootstrap = list_data_bootstrap_underground_train_commuters_1991,
#   #                                                                                                                             time_var = time_at_death_censor,
#   #                                                                                                                             event_var = dead_at_censor,
#   #                                                                                                                             exposure_var = underground,
#   #                                                                                                                             t_start = 0,
#   #                                                                                                                             t_end = 30,
#   #                                                                                                                             predictors = c("sex",
#   #                                                                                                                                            "ethnicity",
#   #                                                                                                                                            "tenure",
#   #                                                                                                                                            "distance_to_work",
#   #                                                                                                                                            "long_term_illness",
#   #                                                                                                                                            "car_access",
#   #                                                                                                                                            "econ_activity",
#   #                                                                                                                                            "social_class",
#   #                                                                                                                                            "marital_status",
#   #                                                                                                                                            "pm25_a_mid",
#   #                                                                                                                                            "age"),
#   #                                                                                                                             method = "glmnet",
#   #                                                                                                                             aggregate_across_years = T,
#   #                                                                                                                             n_years_to_aggregate = 2,
#   #                                                                                                                             family = "binomial")
#   #            ),
#   # 
#   # ### Tube cohort ##########################################################################################################
#   # 
#   # # Estimate survival curves with top 5% of cumulative exposures removed - to deal with potential outliers
#   # tar_target(robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   # 
#   #            get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
#   # 
#   #                                                                                                    function(data){
#   #                                                                                                      data <- data %>%
#   #                                                                                                        dplyr::mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl, n = 20)) %>%
#   #                                                                                                        dplyr::filter(cumulative_pm25_tfl_b != 20)
#   #                                                                                                    }),
#   #                                                                       time_var = time_at_death_censor,
#   #                                                                       event_var = dead_at_censor,
#   #                                                                       treated_var = cumulative_pm25_tfl,
#   #                                                                       linear_predictors = c("sex",
#   #                                                                                             "ethnicity",
#   #                                                                                             "age",
#   #                                                                                             "time_tfl_mid",
#   #                                                                                             "pm25_a_mid"),
#   #                                                                       t_start = 0,
#   #                                                                       t_end = 30,
#   #                                                                       parallelise = FALSE,
#   #                                                                       censor_counts_threshold = 10,
#   #                                                                       aggregate_across_years = TRUE,
#   #                                                                       n_years_to_aggregate = 2,
#   #                                                                       exposure_scaling_factor = 0.5,
#   #                                                                       family = "binomial")
#   # ),
#   # 
#   # tar_target(robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   # 
#   #            get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
#   # 
#   #                                                                                                    function(data){
#   #                                                                                                      data <- data %>%
#   #                                                                                                        dplyr::mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl, n = 20)) %>%
#   #                                                                                                        dplyr::filter(cumulative_pm25_tfl_b != 20)
#   #                                                                                                    }),
#   #                                                                       time_var = time_at_cancer_censor,
#   #                                                                       event_var = cancer_at_censor,
#   #                                                                       treated_var = cumulative_pm25_tfl,
#   #                                                                       linear_predictors = c("sex",
#   #                                                                                             "ethnicity",
#   #                                                                                             "age",
#   #                                                                                             "time_tfl_mid",
#   #                                                                                             "pm25_a_mid"),
#   #                                                                       t_start = 0,
#   #                                                                       t_end = 24,
#   #                                                                       parallelise = FALSE,
#   #                                                                       censor_counts_threshold = 10,
#   #                                                                       aggregate_across_years = TRUE,
#   #                                                                       n_years_to_aggregate = 2,
#   #                                                                       exposure_scaling_factor = 0.5,
#   #                                                                       family = "binomial")
#   # ),
#   # 
#   # tar_target(robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   # 
#   #            get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
#   # 
#   #                                                                                                               function(data){
#   #                                                                                                                 data <- data %>%
#   #                                                                                                                   dplyr::mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl_1991, n = 20)) %>%
#   #                                                                                                                   dplyr::filter(cumulative_pm25_tfl_b != 20)
#   #                                                                                                               }),
#   #                                                                                  time_var = time_at_death_censor,
#   #                                                                                  event_var = dead_at_censor,
#   #                                                                                  treated_var = cumulative_pm25_tfl,
#   #                                                                                  fixed_predictors = c("age", "sex", "ethnicity"),
#   #                                                                                  time_varying_predictors = c("time_tfl_mid",
#   #                                                                                                              "pm25_a_mid"),
#   #                                                                                  t_start = 0,
#   #                                                                                  t_end = 30,
#   #                                                                                  parallelise = FALSE,
#   #                                                                                  censor_counts_threshold = 10,
#   #                                                                                  aggregate_across_years = TRUE,
#   #                                                                                  n_years_to_aggregate = 2,
#   #                                                                                  exposure_scaling_factor = 0.5,
#   #                                                                                  family = "binomial")
#   # ),
#   # 
#   # tar_target(robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   # 
#   #            get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
#   # 
#   #                                                                                                               function(data){
#   #                                                                                                                 data <- data %>%
#   #                                                                                                                   dplyr::mutate(cumulative_pm25_tfl_b = ntile(cumulative_pm25_tfl_1991, n = 20)) %>%
#   #                                                                                                                   dplyr::filter(cumulative_pm25_tfl_b != 20)
#   #                                                                                                               }),
#   #                                                                                  time_var = time_at_cancer_censor,
#   #                                                                                  event_var = cancer_at_censor,
#   #                                                                                  treated_var = cumulative_pm25_tfl,
#   #                                                                                  fixed_predictors = c("age", "sex", "ethnicity"),
#   #                                                                                  time_varying_predictors = c("time_tfl_mid",
#   #                                                                                                              "pm25_a_mid"),
#   #                                                                                  t_start = 0,
#   #                                                                                  t_end = 24,
#   #                                                                                  parallelise = FALSE,
#   #                                                                                  censor_counts_threshold = 10,
#   #                                                                                  aggregate_across_years = TRUE,
#   #                                                                                  n_years_to_aggregate = 2,
#   #                                                                                  exposure_scaling_factor = 0.5,
#   #                                                                                  family = "binomial")
#   # ),
#   # 
#   #   ### Main survival curves for timewalk quality variable equal to 1
#   #   tar_target(results_timewalk_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #              
#   #              get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
#   #                                                                                                      function(df) df[df$qual_timewalk==1,]),
#   #                                                                         time_var = time_at_death_censor,
#   #                                                                         event_var = dead_at_censor,
#   #                                                                         treated_var = cumulative_pm25_tfl,
#   #                                                                         linear_predictors = c("sex",
#   #                                                                                                "ethnicity",
#   #                                                                                                "age",
#   #                                                                                                "time_tfl_mid",
#   #                                                                                                "pm25_a_mid"),
#   #                                                                         t_start = 0,
#   #                                                                         t_end = 30,
#   #                                                                         parallelise = FALSE,
#   #                                                                         censor_counts_threshold = 10,
#   #                                                                         aggregate_across_years = TRUE,
#   #                                                                         n_years_to_aggregate = 2,
#   #                                                                         exposure_scaling_factor = 0.5,
#   #                                                                         family = "binomial")),
#   # 
#   #   tar_target(results_timewalk_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #              
#   #              get_bootstrap_survival_curve_continuous_exposure_g_formula(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_1991,
#   #                                                                                                      function(df) df[df$qual_timewalk==1,]),
#   #                                                                         time_var = time_at_cancer_censor,
#   #                                                                         event_var = cancer_at_censor,
#   #                                                                         treated_var = cumulative_pm25_tfl,
#   #                                                                         linear_predictors = c("sex",
#   #                                                                                               "ethnicity",
#   #                                                                                               "age",
#   #                                                                                               "time_tfl_mid",
#   #                                                                                               "pm25_a_mid"),
#   #                                                                         t_start = 0,
#   #                                                                         t_end = 24,
#   #                                                                         parallelise = FALSE,
#   #                                                                         censor_counts_threshold = 10,
#   #                                                                         aggregate_across_years = TRUE,
#   #                                                                         n_years_to_aggregate = 2,
#   #                                                                         exposure_scaling_factor = 0.5,
#   #                                                                         family = "binomial")
#   #              ),
#   # 
#   #   tar_target(results_timewalk_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #   
#   #                           get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
#   #   
#   #                                                                                                                              function(df) df[df$qual_timewalk_1991 == 1,]),
#   #                                                                                                 time_var = time_at_death_censor,
#   #                                                                                                 event_var = dead_at_censor,
#   #                                                                                                 treated_var = cumulative_pm25_tfl,
#   #                                                                                                 fixed_predictors = c("age", "sex", "ethnicity"),
#   #                                                                                                 time_varying_predictors = c("time_tfl_mid",
#   #                                                                                                                             "pm25_a_mid"),
#   #                                                                                                 t_start = 0,
#   #                                                                                                 t_end = 30,
#   #                                                                                                 parallelise = FALSE,
#   #                                                                                                 censor_counts_threshold = 10,
#   #                                                                                                 aggregate_across_years = TRUE,
#   #                                                                                                 n_years_to_aggregate = 2,
#   #                                                                                                 exposure_scaling_factor = 0.5,
#   #                                                                                                 family = "binomial")
#   #                ),
#   #          
#   #          tar_target(results_timewalk_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   #                     
#   #                     get_bootstrap_survival_curve_continuous_exposure_g_formula_multi_wave(list_data_bootstrap = lapply(list_data_bootstrap_underground_commuters_multi_wave,
#   #                                                                                                                        
#   #                                                                                                                        function(df) df[df$qual_timewalk_1991 == 1,]),
#   #                                                                                                                        time_var = time_at_cancer_censor,
#   #                                                                                                                        event_var = cancer_at_censor,
#   #                                                                                                                        treated_var = cumulative_pm25_tfl,
#   #                                                                                                                        fixed_predictors = c("age", "sex", "ethnicity"),
#   #                                                                                                                        time_varying_predictors = c("time_tfl_mid",
#   #                                                                                                                                                    "pm25_a_mid"),
#   #                                                                                                                        t_start = 0,
#   #                                                                                                                        t_end = 24,
#   #                                                                                                                        parallelise = FALSE,
#   #                                                                                                                        censor_counts_threshold = 10,
#   #                                                                                                                        aggregate_across_years = TRUE,
#   #                                                                                                                        n_years_to_aggregate = 2,
#   #                                                                                                                        exposure_scaling_factor = 0.5,
#   #                                                                                                                        family = "binomial")
#   #                     ),
#   # 
#   ###   proportional hazards models ######################################################################################
# 
  # Cox PH for all-cause mortality in cohort of 1991 tube commuters, continuous exposure data as covariate
  tar_target(model_cox_ph_static_mortality_tube_1991, fit_cox_model(data = data_underground_train_commuters_1991_continuous_exposure %>% mutate(pm25_dose_tfl = 0.012 * cumulative_pm25_tfl),
                                                     event_var = "dead_at_censor",
                                                     time_var = "time_at_death_censor",
                                                     exposure_vars = "pm25_dose_tfl",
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
                                                                    "age",
                                                                    "imd_quintile"),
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
                                                                    "age",
                                                                    "imd_quintile"),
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
                            'PM2.5 dose TfL' represents the hazard ratio associated wth a one-unit increase in inhaled commute PM2.5 dose. In both analyses, we adjusted for sex, ethnicity, tenure,
                            distance to work, long-term illness, car_access, economic activity, social class, marital status, ambient PM2.5
                            exposure, age, and IMD quintile.") %>%
               gtsave("For publication/Supplementary/Table_2.docx"))
# 
#   ######################################################################################################################
#   ### Plot outputs from statistical modelling ##########################################################################
#   ######################################################################################################################
# 
#   ### Plots for mortality outcomes #####################################################################################
# 
#   # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_mortality_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_mortality_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Mortality, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_1991,
# 
#                make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991,
#                                         time_var = t,
#                                         survival_prob_var = survival_prob,
#                                         survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                         id_var = id,
#                                         exposure_var = underground,
#                                         n_bootstrap_samples_to_plot = 100,
#                                         n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Mortality, static")
#   ),
# 
#   # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_g_formula_mortality_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Mortality, static")
#   ),
# 
#   ### Plots of mortality survival curves for multi-wave exposures ------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
# 
#                make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
#                                         time_var = t,
#                                         survival_prob_var = survival_prob,
#                                         survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                         id_var = id,
#                                         exposure_var = underground,
#                                         n_bootstrap_samples_to_plot = 100,
#                                         n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Mortality, sequential")
#              ),
# 
#   tar_target(plot_survival_curve_mortality_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_mortality_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Mortality, sequential")
#   ),
# 
#   ### Plots for plausible mortality outcomes #####################################################################################
# 
#   # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_plausible_mortality_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible mortality, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible mortality, static")
#   ),
# 
#   # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible mortality, static")
#   ),
# 
#   ### Plots of mortality survival curves for multi-wave exposures ------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible mortality, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_mortality_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible mortality, sequential")
#   ),
# 
#   ### Plots for any cancer outcomes ###############################################################################################
# 
#   # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Cancer, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Cancer, static")
#   ),
# 
#   # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_g_formula_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Cancer, static")
#   ),
# 
#   ### Plots of cancer survival curves for multi-wave exposures ------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Cancer, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_cancer_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_cancer_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Cancer, sequential")
#   ),
# 
#   ### Plots for plausible cancer outcomes -----------------------------------------------------------------------------------------
# 
#   # Plots of survival curves (standard + IPW) - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_plausible_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible cancer, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible cancer, static")
#   ),
# 
#   # Plots of g-formula based survival curves - tube/train exposure 1991 cohort
#   tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible cancer, static")
#   ),
# 
#   ### Plots of plausible cancer survival curves for multi-wave exposures ------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible cancer, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_plausible_cancer_tube_vs_train_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter") +
#                ggtitle("Plausible cancer, sequential")
#   ),
# 
#   ### Plots from sex-stratified analyses -----------------------------------------------------------------------------------------------------
#   tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
#                                       time_var = t,
#                                       sex_var = sex,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = underground,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter",
#                     linetype = "Sex") +
#                ggtitle("Mortality, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = underground,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter",
#                     linetype = "Sex") +
#                ggtitle("Cancer, static")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = underground,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter",
#                     linetype = "Sex") +
#                ggtitle("Mortality, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = underground,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Underground commuter",
#                     linetype = "Sex") +
#                ggtitle("Cancer, sequential")
#   ),
# 
#   ############################################################################################################################################
#   ### PLOTS FOR CONTINUOUS EXPOSURE - G-FORMULA ##############################################################################################
#   ############################################################################################################################################
# 
#   ### Static analysis ------------------------------------------------------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
# 
#                make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#                                         time_var = t,
#                                         survival_prob_var = survival_prob,
#                                         survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                         id_var = id,
#                                         exposure_var = cumulative_pm25_tfl,
#                                         n_bootstrap_samples_to_plot = 100,
#                                         n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Exposure scenario") +
#                ggtitle("Mortality, static")
#              ),
# 
#   tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 3) +
#                labs(x = "",
#                     y = "Survival\nprobability",
#                     colour = "Exposure scenario") +
#                ggtitle("Plausible mortality, static")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "",
#                     y = "",
#                     colour = "Exposure scenario") +
#                ggtitle("Cancer, static")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_1991,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario") +
#                ggtitle("Plausible cancer, static")
#   ),
# 
#   ### Sequential analysis -----------------------------------------------------------------------------------------------------------------------------------
# 
#   tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
# 
#                make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#                                         time_var = t,
#                                         survival_prob_var = survival_prob,
#                                         survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                         id_var = id,
#                                         exposure_var = cumulative_pm25_tfl,
#                                         n_bootstrap_samples_to_plot = 100,
#                                         n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Exposure scenario") +
#                ggtitle("Mortality, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 3) +
#                labs(x = "Years since 1991",
#                     y = "Survival\nprobability",
#                     colour = "Exposure scenario") +
#                ggtitle("Plausible mortality, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 2) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario") +
#                ggtitle("Cancer, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
# 
#              make_plot_survival_curve(data = results_bootstrap_survival_curve_g_formula_plausible_cancer_tube_continuous_exposure_multi_wave,
#                                       time_var = t,
#                                       survival_prob_var = survival_prob,
#                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                       id_var = id,
#                                       exposure_var = cumulative_pm25_tfl,
#                                       n_bootstrap_samples_to_plot = 100,
#                                       n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario") +
#                ggtitle("Plausible cancer, sequential")
#   ),
# 
#   ### Plots from sex-stratified analysis --------------------------------------------------------------------------------------------------------------------
#   tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = cumulative_pm25_tfl,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario",
#                     linetype = "Sex") +
#                ggtitle("Mortality, static")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = cumulative_pm25_tfl,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario",
#                     linetype = "Sex") +
#                ggtitle("Cancer, static")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = cumulative_pm25_tfl,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario",
#                     linetype = "Sex") +
#                ggtitle("Mortality, sequential")
#   ),
# 
#   tar_target(plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex,
# 
#              make_plot_survival_curve_by_sex(data = results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex,
#                                              time_var = t,
#                                              sex_var = sex,
#                                              survival_prob_var = survival_prob,
#                                              survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#                                              id_var = id,
#                                              exposure_var = cumulative_pm25_tfl,
#                                              n_bootstrap_samples_to_plot = 100,
#                                              n_years_to_aggregate = 5) +
#                labs(x = "Years since 1991",
#                     y = "",
#                     colour = "Exposure scenario",
#                     linetype = "Sex") +
#                ggtitle("Cancer, sequential")
#   ),
# 
#   # ### Robustness plots --------------------------------------------------------------------------------------------------------------------------------------
#   # 
#   # tar_target(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   # 
#   #            make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #                                     time_var = t,
#   #                                     survival_prob_var = survival_prob,
#   #                                     survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                     id_var = id,
#   #                                     exposure_var = cumulative_pm25_tfl,
#   #                                     n_bootstrap_samples_to_plot = 100,
#   #                                     n_years_to_aggregate = 2) +
#   #              labs(x = "",
#   #                   y = "Survival\nprobability",
#   #                   colour = "Exposure scenario") +
#   #              ggtitle("Mortality, static")
#   # ),
#   # 
#   # tar_target(plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   # 
#   #            make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #                                     time_var = t,
#   #                                     survival_prob_var = survival_prob,
#   #                                     survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                     id_var = id,
#   #                                     exposure_var = cumulative_pm25_tfl,
#   #                                     n_bootstrap_samples_to_plot = 100,
#   #                                     n_years_to_aggregate = 2) +
#   #              labs(x = "",
#   #                   y = "",
#   #                   colour = "Exposure scenario") +
#   #              ggtitle("Cancer, static")
#   # ),
#   # 
#   # tar_target(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   # 
#   #            make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #                                     time_var = t,
#   #                                     survival_prob_var = survival_prob,
#   #                                     survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                     id_var = id,
#   #                                     exposure_var = cumulative_pm25_tfl,
#   #                                     n_bootstrap_samples_to_plot = 100,
#   #                                     n_years_to_aggregate = 2) +
#   #              labs(x = "Years since 1991",
#   #                   y = "Survival\nprobability",
#   #                   colour = "Exposure scenario") +
#   #              ggtitle("Mortality, sequential")
#   # ),
#   # 
#   # tar_target(plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   # 
#   #            make_plot_survival_curve(data = robustness_results_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   #                                     time_var = t,
#   #                                     survival_prob_var = survival_prob,
#   #                                     survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                     id_var = id,
#   #                                     exposure_var = cumulative_pm25_tfl,
#   #                                     n_bootstrap_samples_to_plot = 100,
#   #                                     n_years_to_aggregate = 2) +
#   #              labs(x = "Years since 1991",
#   #                   y = "",
#   #                   colour = "Exposure scenario") +
#   #              ggtitle("Cancer, sequential")
#   # ),
#   # 
#   #   tar_target(plot_results_timewalk_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #              
#   #              make_plot_survival_curve(data = results_timewalk_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #                                                                             time_var = t,
#   #                                                                             survival_prob_var = survival_prob,
#   #                                                                             survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                                                             id_var = id,
#   #                                                                             exposure_var = cumulative_pm25_tfl,
#   #                                                                             n_bootstrap_samples_to_plot = 100,
#   #                                                                             n_years_to_aggregate = 2) +
#   #                                                      labs(x = "Years since 1991",
#   #                                                           y = "",
#   #                                                           colour = "Exposure scenario") +
#   #                                                      ggtitle("Mortality, static")
#   #              
#   #              ),
#   # 
#   #   tar_target(plot_results_timewalk_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #              
#   #              make_plot_survival_curve(data = results_timewalk_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #                                       time_var = t,
#   #                                       survival_prob_var = survival_prob,
#   #                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                       id_var = id,
#   #                                       exposure_var = cumulative_pm25_tfl,
#   #                                       n_bootstrap_samples_to_plot = 100,
#   #                                       n_years_to_aggregate = 2) +
#   #                labs(x = "Years since 1991",
#   #                     y = "",
#   #                     colour = "Exposure scenario") +
#   #                ggtitle("Cancer, static")
#   #              
#   #   ),
#   #   
#   #   tar_target(plot_results_timewalk_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #              
#   #              make_plot_survival_curve(data = results_timewalk_bootstrap_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #                                       time_var = t,
#   #                                       survival_prob_var = survival_prob,
#   #                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                       id_var = id,
#   #                                       exposure_var = cumulative_pm25_tfl,
#   #                                       n_bootstrap_samples_to_plot = 100,
#   #                                       n_years_to_aggregate = 2) +
#   #                labs(x = "Years since 1991",
#   #                     y = "",
#   #                     colour = "Exposure scenario") +
#   #                ggtitle("Mortality, sequential")
#   #              
#   #   ),
#   #   
#   #   tar_target(plot_results_timewalk_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   #              
#   #              make_plot_survival_curve(data = results_timewalk_bootstrap_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave,
#   #                                       time_var = t,
#   #                                       survival_prob_var = survival_prob,
#   #                                       survival_prob_difference_final_period_var = survival_prob_difference_final_period,
#   #                                       id_var = id,
#   #                                       exposure_var = cumulative_pm25_tfl,
#   #                                       n_bootstrap_samples_to_plot = 100,
#   #                                       n_years_to_aggregate = 2) +
#   #                labs(x = "Years since 1991",
#   #                     y = "",
#   #                     colour = "Exposure scenario") +
#   #                ggtitle("Cancer, sequential")
#   #              
#   #   ),
#   # 
#   # 
#   # ### Miscellaneous plots -----------------------------------------------------------------------------------------------------------------------------------
#   # 
#   # # Summary plot of exposure data
#   # tar_target(patchwork_summary_tfl_exposure_tube_cohort, make_patchwork_plot(list = list(plot_bins_avg_pm25_tube_cohort_1991,
#   #                                                                                        plot_bins_time_tfl_tube_cohort_1991,
#   #                                                                                        plot_bins_cumulative_pm25_tube_cohort_1991),
#   #                                                                            title = "Summary of binned Transport for London air pollution exposures and travel times",
#   #                                                                            ncol = 1) %>%
#   # 
#   #              ggsave("For publication/Main/Figure_1.png", ., width = 8, height = 8),
#   #            format= "file"
#   #            ),
#   # 
#   # # Error bar plot for point estimates of final period risk differences under alternative IPW procedure
#   # tar_target(plot_survival_prob_difference_final_period_alternate_ipw, robustness_survival_prob_difference_final_period_alternate_ipw %>%
#   # 
#   #              dplyr::mutate(loo_covariate = factor(loo_covariate,
#   #                                            levels = c("none", "age", "car_access", "distance_to_work", "econ_activity", "ethnicity", "long_term_illness",
#   #                                                                      "marital_status", "pm25_a_mid", "sex", "social_class", "tenure"),
#   #                                            labels = c("None", "Age", "Car access", "Distance to work", "Economic activity", "Ethnicity", "Long-term illness",
#   #                                                       "Marital status", "Ambient PM2.5 exposure", "Sex", "Social class", "Tenure"))) %>%
#   # 
#   #              ggplot() +
#   # 
#   #              geom_point(aes(x = loo_covariate, y = survival_prob_difference_point_estimate * 100)) +
#   # 
#   #              geom_errorbar(aes(x = loo_covariate, ymin = ci_lower_bound * 100, ymax = ci_upper_bound * 100)) +
#   # 
#   #              ylim(-5, 5) +
#   # 
#   #              geom_hline(yintercept = 0, linetype = "dashed") +
#   # 
#   #              coord_flip() +
#   # 
#   #              plot_opts +
#   # 
#   #              ggtitle("Leave-one-out covariate") +
#   # 
#   #              labs(x = "",
#   #                   y = "Final period survival\nprobability difference (%)")
#   #            ),
#   # 
#   ###########################################################################################################################################################
#   ### COMBINE PLOTS USING PATCHWORK #########################################################################################################################
#   ###########################################################################################################################################################
# 
#   tar_target(patchwork_survival_curves_ipw_main_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_ipw_mortality_tube_vs_train_1991,
#                                                                                                plot_survival_curve_ipw_cancer_tube_vs_train_1991,
#                                                                                                plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave,
#                                                                                                plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave),
#                                                                                          title = "Weighted survival curves for mortality and cancer - underground vs. train cohort",
#                                                                                                 legend_position = "bottom",
#                                                                                                 ncol = 2,
#                                                                                          guides = "collect") %>%
# 
#                ggsave("For publication/Main/Figure_2.png", ., height = 8, width = 8, create.dir = TRUE),
#              format = "file"
#   ),
# 
#   tar_target(patchwork_survival_curves_ipw_supplementary_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_ipw_plausible_mortality_tube_vs_train_1991,
#                                                                                                plot_survival_curve_ipw_plausible_cancer_tube_vs_train_1991,
#                                                                                                plot_survival_curve_ipw_plausible_mortality_tube_vs_train_multi_wave,
#                                                                                                plot_survival_curve_ipw_plausible_cancer_tube_vs_train_multi_wave),
#                                                                                    title = "Weighted survival curves for plausible mortality and cancer - underground vs. train cohort",
#                                                                                    legend_position = "bottom",
#                                                                                    ncol = 2,
#                                                                                    guides = "collect") %>%
# 
#                ggsave("For publication/Supplementary/Figure_1.png", ., height = 8, width = 8, create.dir = TRUE),
#              format = "file"
#   ),
# 
#   tar_target(patchwork_survival_curves_unweighted_main_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_mortality_tube_vs_train_1991,
#                                                                                                plot_survival_curve_cancer_tube_vs_train_1991,
#                                                                                                plot_survival_curve_mortality_tube_vs_train_multi_wave,
#                                                                                                plot_survival_curve_cancer_tube_vs_train_multi_wave),
#                                                                                    title = "Unweighted survival curves for mortality and cancer - underground vs. train cohort",
#                                                                                    legend_position = "bottom",
#                                                                                    ncol = 2,
#                                                                                    guides = "collect") %>%
# 
#                ggsave("For publication/Supplementary/Figure_2.png", ., height = 8, width = 8, create.dir = TRUE),
#              format = "file"
#   ),
# 
#   tar_target(patchwork_survival_curves_g_formula_static_tube_vs_train, make_patchwork_plot(list = list(plot_survival_curve_g_formula_mortality_tube_vs_train_1991,
#                                                                                                             plot_survival_curve_g_formula_cancer_tube_vs_train_1991,
#                                                                                                        plot_survival_curve_g_formula_plausible_mortality_tube_vs_train_1991,
#                                                                                                        plot_survival_curve_g_formula_plausible_cancer_tube_vs_train_1991),
#                                                                                                    title = "G-formula survival curves for mortality and cancer - underground vs. train cohort",
#                                                                                          legend_position = "bottom",
#                                                                                          ncol = 2,
#                                                                                          guides = "collect") %>%
# 
#                ggsave("For publication/Supplementary/Figure_3.png", ., height = 8, width = 8, create.dir = TRUE),
#              format = "file"
#   ),
# 
#   tar_target(
#     patchwork_survival_curves_g_formula_main_tube_continuous_exposure, make_patchwork_plot(list = list(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#                                                                                                               plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#                                                                                                        plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#                                                                                                        plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave),
#                                                                                                      legend_position = "bottom",
#                                                                                                      title = "G-formula survival curves for mortality and cancer - underground cohort",
#                                                                                                      ncol = 2,
#                                                                                                      guides = "collect") %>%
# 
#       ggsave("For publication/Main/Figure_3.png", ., height = 8, width = 8, create.dir = TRUE),
#     format = "file"
#   ),
# 
#   tar_target(
#     patchwork_survival_curves_g_formula_supplementary_tube_continuous_exposure, make_patchwork_plot(list = list(plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_1991,
#                                                                                                        plot_survival_curve_g_formula_plausible_mortality_tube_continuous_exposure_multi_wave),
#                                                                                            legend_position = "bottom",
#                                                                                            title = "G-formula survival curves for plausible mortality - underground cohort",
#                                                                                            ncol = 2,
#                                                                                            guides = "collect") %>%
# 
#       ggsave("For publication/Supplementary/Figure_4.png", ., height = 8, width = 8, create.dir = TRUE),
#     format = "file"
#   ),
#   # 
#   # tar_target(
#   #   patchwork_survival_curves_g_formula_robustness_tube_continuous_exposure, make_patchwork_plot(list = list(plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #                                                                                                      plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #                                                                                                      plot_robustness_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #                                                                                                      plot_robustness_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave),
#   #                                                                                          legend_position = "bottom",
#   #                                                                                          title = "G-formula survival curves for mortality and cancer - underground cohort, high exposures removed",
#   #                                                                                          ncol = 2,
#   #                                                                                          guides = "collect") %>%
#   # 
#   #     ggsave("For publication/Supplementary/Figure_5.png", ., height = 8, width = 8, create.dir = TRUE),
#   #   format = "file"
#   # ),
#   # 
#   # tar_target(patchwork_ipw_robustness, make_patchwork_plot(list = list(love_plot_data_underground_train_commuters_1991_ipw,
#   #                                                                      plot_survival_prob_difference_final_period_alternate_ipw),
#   #                                                          title = "Inverse probability weighting - 1991 covariate balance and leave-one-out sensitivity analysis",
#   #                                                          ncol = 2,
#   #                                                          legend_position = "bottom") %>%
#   # 
#   #              ggsave("For publication/Main/Figure_4.png", ., height = 8, width = 8),
#   #            format= "file"),
# 
#   ### Plots from stratified analysis by sex
#   tar_target(
#     patchwork_survival_curves_ipw_supplementary_stratified_sex, make_patchwork_plot(list = list(plot_survival_curve_ipw_mortality_tube_vs_train_1991_by_sex,
#                                                                                                 plot_survival_curve_ipw_cancer_tube_vs_train_1991_by_sex,
#                                                                                                 plot_survival_curve_ipw_mortality_tube_vs_train_multi_wave_by_sex,
#                                                                                                 plot_survival_curve_ipw_cancer_tube_vs_train_multi_wave_by_sex),
#                                                                                     legend_position = "bottom",
#                                                                                     title = "IPW survival curves for mortality and cancer - stratified by sex",
#                                                                                     ncol = 2,
#                                                                                     guides = "collect") %>%
#       ggsave("For publication/Supplementary/Figure_6.png", ., height = 8, width = 8, create.dir = TRUE)
#   ),
# 
#   tar_target(
#     patchwork_survival_curves_g_formula_supplementary_tube_continuous_exposure_stratified_sex, make_patchwork_plot(list = list(plot_survival_curve_g_formula_mortality_tube_continuous_exposure_1991_by_sex,
#                                                                                                                                plot_survival_curve_g_formula_cancer_tube_continuous_exposure_1991_by_sex,
#                                                                                                                                plot_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave_by_sex,
#                                                                                                                                plot_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave_by_sex),
#                                                                                     legend_position = "bottom",
#                                                                                     title = "G-formula survival curves for mortality and cancer - stratified by sex",
#                                                                                     ncol = 2,
#                                                                                     guides = "collect") %>%
#       ggsave("For publication/Supplementary/Figure_7.png", ., height = 8, width = 8, create.dir = TRUE)
#   )#,
#   # 
#   #   tar_target(patchwork_survival_curves_timewalk_g_formula_supplementary_continuous_exposure,
#   #              
#   #              make_patchwork_plot(list = list(plot_results_timewalk_survival_curve_g_formula_mortality_tube_continuous_exposure_1991,
#   #                                              plot_results_timewalk_survival_curve_g_formula_cancer_tube_continuous_exposure_1991,
#   #                                              plot_results_timewalk_survival_curve_g_formula_mortality_tube_continuous_exposure_multi_wave,
#   #                                              plot_results_timewalk_survival_curve_g_formula_cancer_tube_continuous_exposure_multi_wave),
#   #                                  legend_position = "bottom",
#   #                                  title = "G-formula survival curves for mortality and cancer - walking time quality indicator",
#   #                                  ncol = 2,
#   #                                  guides = "collect") %>%
#   #                
#   #                ggsave("For publication/Supplementary/Figure_8.png", ., height = 8, width = 8, create.dir = TRUE)
#   #              )
 )