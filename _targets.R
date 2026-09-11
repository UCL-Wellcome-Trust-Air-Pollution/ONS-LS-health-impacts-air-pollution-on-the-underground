### Script name: _targets.R
### Author: CK
### Last edit: 27-05-2025

# Description ------------------------------------------------------------------

# Main targets script to define analysis pipeline for ONS-LS tube study
# Different sections of the analysis are stored under different headings

################################################################################
### SETUP ######################################################################
################################################################################

# Load necessary packages to run pipeline - there are some restrictions about 
# downloading packages on the SRS so unfortunately not able to use renv --------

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

# Load and clean raw ONS-LS data
  
  tar_target(data_ons_ls_raw, read_dta(path_data_ons_ls_raw) %>%
                  as_tibble()),
  
  tar_target(data_ons_ls_cleaned, clean_data_ons_ls(data_ons_ls_raw),
             deployment = "main"),
  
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
                                                                    data_ons_ls_cleaned = data_ons_ls_cleaned),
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
  
  # In this section, we generate two cohorts: people taking the tube in 1991 with available PM2.5 exposure data,
  # and people taking either the tube or train in 1991 with available PM2.5 exposure data. We also generate
  # two further 'multi-wave datasets which have the same individuals, but include covariates from multiple Census waves
  # i.e. 2001 and 2011
  
  # Make cohort of 1991 tube commuters
  tar_target(data_underground_commuters_1991, data_ons_ls_cleaned_pm25_long %>%
               
               dplyr::filter(in_census == 1) %>%
               
               # Generate column capturing the last census wave the respondent is observed at
               # (used to define censoring mechanism later)
               dplyr::mutate(last_census = max(census_wave, na.rm = TRUE),
                             .by = coreno) %>%
               
               # Filter 1991 census
               dplyr::filter(census_wave == 1991, 
                             !is.na(cumulative_pm25_tfl),
                             transit == "Underground") %>%
               
               # Select outcome data and covariates
               dplyr::select(coreno, year_of_death, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      age_at_censor, sex, age, cancer_at_censor, year_of_first_cancer,
                      plausible_cancer_at_censor, year_of_first_plausible_cancer, ethnicity:occupation_major_group, 
                      social_class, marital_status, pm25_a_mid, time_tfl_mid, pm25_tfl_mid, cumulative_pm25_tfl,
                      qual_coefvar, qual_timetube, qual_timewalk, last_census) %>%
               
               # Filter observations with missing covariates
               dplyr::filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status),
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
               dplyr::mutate(time_at_death_censor = if_else(!is.na(time_at_cancer_censor) & time_at_cancer_censor > time_at_death_censor, time_at_cancer_censor, time_at_death_censor)) %>%
               
               # Coarsen outcomes to coarser time grid
               dplyr::mutate(time_at_death_censor = if_else(time_at_death_censor <= 3, 1L, (time_at_death_censor - 2L) %/% 2L + 1L),
                             time_at_cancer_censor = if_else(time_at_cancer_censor <= 3, 1L, (time_at_cancer_censor - 2L) %/% 2L + 1L),
                             time_at_plausible_cancer_censor = if_else(time_at_plausible_cancer_censor <= 3, 1L, (time_at_plausible_cancer_censor - 2L) %/% 2L + 1L))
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
                      marital_status, pm25_a_mid, cumulative_pm25_tfl, qual_coefvar, qual_timetube, qual_timewalk, last_census, in_london) %>%
               
               # Filter observations with missing covariates (note we don't need to remove missing `time_tfl_mid` and `pm25_tfl_mid` as we don't use them in calculations)
               dplyr::filter(
                 if_all(c(sex, ethnicity:occupation_major_group, social_class, marital_status, pm25_a_mid),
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
  tar_target(data_underground_commuters_multi_wave,

             data_ons_ls_cleaned_pm25 %>%

               dplyr::filter(in_census_1991 == 1,
                             transit_1991  == "Underground") %>%
               
               # Search for missing covariates across census waves
               dplyr::mutate(missing_covars_2001 = if_else(if_any(c(sex_2001, ethnicity_2001, tenure_2001, distance_to_work_2001, 
                                                                    long_term_illness_2001, car_access_2001, econ_activity_2001, 
                                                                    social_class_2001, marital_status_2001, age_2001), is.na), 1, 0),
                             missing_covars_2011 = if_else(if_any(c(sex_2011, ethnicity_2011, tenure_2011, distance_to_work_2011, 
                                                                    long_term_illness_2011, car_access_2011, econ_activity_2011, 
                                                                    social_class_2011, marital_status_2011, age_2011), is.na), 1, 0)) %>%
  
  # Create 'missing treatment' indicator
  dplyr::mutate(missing_treat_2001 = if_else(transit_2001 == "Underground" & is.na(cumulative_pm25_tfl_2001), 1, 0),
                missing_treat_2011 = if_else(transit_2011 == "Underground" & is.na(cumulative_pm25_tfl_2011), 1, 0)) %>%
  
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
                                                                        "time_tfl_mid",
                                                                        "age",
                                                                        "qual"))) %>%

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
               
               # Create time-varying indicator for commuting on underground in each Census wave 
               dplyr::mutate(underground_commuter_1991 = 1,
                             underground_commuter_2001 = if_else(transit_2001 == "Underground", 1, 0),
                             underground_commuter_2011 = if_else(transit_2011 == "Underground", 1, 0)) %>%
               
               # Edit cumulative exposure variable such that it is set to 0 if commute mode is not underground
               dplyr::mutate(cumulative_pm25_tfl_2001 = if_else(underground_commuter_2001 == 1, cumulative_pm25_tfl_2001, 0),
                             cumulative_pm25_tfl_2011 = if_else(underground_commuter_2011 == 1, cumulative_pm25_tfl_2011, 0)) %>%
               
               # Remove observations with social_class = "Armed forces" due to very few observations
               dplyr::filter((social_class_2001 != "Armed forces" | is.na(social_class_2001)) & (social_class_2011 != "Armed forces" | is.na(social_class_2011))) %>%
               
               reshape_decadal() %>%
    
    # Change outcome variables to lie on coarser time grid
    dplyr::mutate(time_at_death_censor = pmin(ceiling(time_at_death_censor / 2), 15),
                  time_at_cancer_censor = pmin(ceiling(time_at_cancer_censor / 2), 12),
                  time_at_plausible_cancer_censor = pmin(ceiling(time_at_plausible_cancer_censor / 2), 12)) %>%
    
    # Select covariates corresponding to coarse grid
    dplyr::select(c(coreno, dead_at_censor, plausible_dead_at_censor, 
                    implausible_dead_at_censor, cancer_at_censor, 
                    plausible_cancer_at_censor, time_at_death_censor, time_at_cancer_censor, time_at_plausible_cancer_censor, 
                    matches(paste0("_(", paste(seq(1, 29, by = 2), collapse = "|"), ")$")))) %>%
    dplyr::rename_with( .fn = ~ {
      old_num <- as.integer(sub(".*_(\\d+)$", "\\1", .x))
      new_num <- (old_num + 1) / 2
      base_name <- sub("_\\d+$", "", .x)
      paste0(base_name, "_", new_num)
    }, .cols = matches(paste0("_(", paste(seq(1, 29, by = 2), collapse = "|"), ")$")))
    
  ),

  # Generate multi-wave cohort of underground and train commuters in 1991
  tar_target(data_underground_train_commuters_multi_wave,

             data_ons_ls_cleaned_pm25 %>%

               dplyr::filter(in_census_1991 == 1,
                             transit_1991 %in% c("Underground",
                                                 "Train")) %>%
               
               # Search for missing covariates across census waves
               dplyr::mutate(missing_covars_2001 = if_else(if_any(c(sex_2001, ethnicity_2001, tenure_2001, distance_to_work_2001, 
                                                             long_term_illness_2001, car_access_2001, econ_activity_2001, 
                                                             social_class_2001, marital_status_2001, age_2001), is.na), 1, 0),
                             missing_covars_2011 = if_else(if_any(c(sex_2011, ethnicity_2011, tenure_2011, distance_to_work_2011, 
                                                                    long_term_illness_2011, car_access_2011, econ_activity_2011, 
                                                                    social_class_2011, marital_status_2011, age_2011), is.na), 1, 0)) %>%
               
               # Create new variable which captures last census wave when an individual deviated from protocol - people deviate from protocol
               # if they are living in London (captured by ambient PM2.5 variable) and they change their commute mode from tube to train or vice versa.
               # Default is NA in which case individual did not deviate from protocol
               dplyr::mutate(last_census_wave_on_protocol = case_when(transit_1991 == "Underground" & !is.na(pm25_a_mid_2001) & transit_2001 == "Train" ~ 1991,
                                                                     transit_1991 == "Train" & !is.na(pm25_a_mid_2001) & transit_2001 == "Underground" ~ 1991)) %>%
               
               dplyr::mutate(last_census_wave_on_protocol = case_when(transit_1991 == "Underground" & is.na(last_census_wave_on_protocol) & !is.na(pm25_a_mid_2011) & transit_2011 == "Train" ~ 2001,
                                                                      transit_1991 == "Train" & is.na(last_census_wave_on_protocol) & !is.na(pm25_a_mid_2011) & transit_2011 == "Underground" ~ 2001,
                                                                      .default = last_census_wave_on_protocol)) %>%

               # Generate column capturing the last census wave the respondent is observed at
               # (used to define censoring mechanism later). Here we censor people if they have missing values for the covariates in a Census wave and if they deviate from protocol
               dplyr::mutate(last_census = case_when(in_census_2001 == 0 ~ 1991,
                                                     in_census_2001 == 1 & missing_covars_2001 == 1 ~ 1991,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 0 ~ 2001,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 1 & missing_covars_2011 == 1 ~ 2001,
                                                     in_census_2001 == 1 & missing_covars_2001 == 0 & in_census_2011 == 1 & missing_covars_2011 == 0 ~ 2011),
                             .by = coreno) %>%
               
               # If last_census_wave_on_protocol < last_census, set last_census to last_census_wave_on_protocol
               dplyr::mutate(last_census = if_else(!is.na(last_census_wave_on_protocol) & last_census_wave_on_protocol < last_census, last_census_wave_on_protocol, last_census)) %>%

               # Select outcome, treatment variables and covariates
               dplyr::select(coreno, dead_at_censor, plausible_dead_at_censor, implausible_dead_at_censor, respiratory_dead_at_censor, cardio_dead_at_censor, neuro_dead_at_censor,
                      cancer_at_censor, plausible_cancer_at_censor, last_census, last_census_wave_on_protocol,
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
                                                                        "qual"))) %>%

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
               dplyr::mutate(underground_protocol_1991 = if_else(transit_1991 == "Underground", 1, 0),
                             underground_protocol_2001 = case_when(underground_protocol_1991 == 1 & (is.na(last_census_wave_on_protocol) | last_census_wave_on_protocol == 2001) ~ 1,
                                                                underground_protocol_1991 == 0 & (is.na(last_census_wave_on_protocol) | last_census_wave_on_protocol == 2001) ~ 0,
                                                                .default = NA),
                             underground_protocol_2011 = case_when(underground_protocol_1991 == 1 & !is.na(underground_protocol_2001) & is.na(last_census_wave_on_protocol) ~ 1,
                                                                underground_protocol_1991 == 0 & !is.na(underground_protocol_2001) & is.na(last_census_wave_on_protocol) ~ 0,
                                                                .default = NA)) %>%
               
               # Remove observations with social_class = "Armed forces" due to very few observations
               dplyr::filter((social_class_2001 != "Armed forces" | is.na(social_class_2001)) & (social_class_2011 != "Armed forces" | is.na(social_class_2011))) %>%
               
               reshape_decadal()

             ),

  ### Make male/female cohorts from static datasets - underground cohort
  tar_target(data_underground_commuters_1991_male,
             
             dplyr::filter(data_underground_commuters_1991, .data$sex == "Male") %>% 
               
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

  tar_target(data_underground_commuters_1991_female,
           
             dplyr::filter(data_underground_commuters_1991, .data$sex == "Female") %>% 
               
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
  tar_target(data_underground_commuters_multi_wave_male,

             dplyr::filter(data_underground_commuters_multi_wave, .data$sex_1 == "Male") %>% 
               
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

  tar_target(data_underground_commuters_multi_wave_female,

             dplyr::filter(data_underground_commuters_multi_wave, .data$sex_1 == "Female") %>% 
               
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

  tar_target(data_underground_commuters_1991_lmtp, reshape_for_lmtp(data_underground_commuters_1991)),

tar_target(data_underground_train_commuters_1991_male_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_male)),

tar_target(data_underground_commuters_1991_male_lmtp, reshape_for_lmtp(data_underground_commuters_1991_male)),

tar_target(data_underground_train_commuters_1991_female_lmtp, reshape_for_lmtp(data_underground_train_commuters_1991_female)),

tar_target(data_underground_commuters_1991_female_lmtp, reshape_for_lmtp(data_underground_commuters_1991_female)),

# Multi-wave data
tar_target(data_underground_commuters_multi_wave_lmtp, reshape_for_lmtp(data_underground_commuters_multi_wave)),

tar_target(data_underground_commuters_multi_wave_male_lmtp, reshape_for_lmtp(data_underground_commuters_multi_wave_male)),

tar_target(data_underground_commuters_multi_wave_female_lmtp, reshape_for_lmtp(data_underground_commuters_multi_wave_female)),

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
                                                   "age"),
                                      cens = paste0("cens_mortality_", 1:31),
                                      list_shift = list(static_binary_off,
                                                        static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_mortality_", 1:31),
                                    compete = paste0("implausible_mortality_", 1:31),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_plausible_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:15),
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
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                       }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("plausible_mortality_", 1:15),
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
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   compete = paste0("implausible_mortality_", 1:15),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:12),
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
                                                "age"),
                                   cens = paste0("cens_cancer_", 1:12),
                                   compete = paste0("mortality_", 1:12),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("plausible_cancer_", 1:12),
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
                                                "age"),
                                   cens = paste0("cens_plausible_cancer_", 1:12),
                                   compete = paste0("mortality_", 1:12),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
                                                 "age"),
                                    cens = paste0("cens_mortality_", 1:31),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_mortality_", 1:31),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                                 "age"),
                                    cens = paste0("cens_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_male_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:15),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_female_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:15),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_male_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:12),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age"),
                                   cens = paste0("cens_cancer_", 1:12),
                                   compete = paste0("mortality_", 1:12),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
           
           get_survival_curve_lmtp(data_underground_commuters_1991_female_lmtp,
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:12),
                                   baseline = c("ethnicity",
                                                "tenure", 
                                                "distance_to_work",
                                                "long_term_illness",
                                                "car_access", 
                                                "econ_activity",
                                                "social_class", 
                                                "marital_status",
                                                "pm25_a_mid",
                                                "age"),
                                   cens = paste0("cens_cancer_", 1:12),
                                   compete = paste0("mortality_", 1:12),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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
            
            get_survival_curve_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                    trt = paste0("underground_protocol_", 1:31),
                                    outcomes = paste0("mortality_", 1:31),
                                    baseline = c("sex_1", 
                                                 "ethnicity_1",
                                                 "age_1"),
                                    time_vary = lapply(1:31, function(x){
                                      paste0(c("tenure", 
                                               "distance_to_work",
                                               "long_term_illness",
                                               "car_access", 
                                               "econ_activity",
                                               "social_class", 
                                               "marital_status"), "_", x)
                                    }),
                                    cens = paste0("cens_mortality_", 1:31),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                    k = 0,
                                    folds = 5)),
 
 # Plausible mortality
 tar_target(results_lmtp_plausible_mortality_underground_vs_train_sequential, 
            
            get_survival_curve_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                    trt = paste0("underground_protocol_", 1:31),
                                    outcomes = paste0("plausible_mortality_", 1:31),
                                    baseline = c("sex_1", 
                                                 "ethnicity_1",
                                                 "age_1"),
                                    time_vary = lapply(1:31, function(x){
                                      paste0(c("tenure", 
                                               "distance_to_work",
                                               "long_term_illness",
                                               "car_access", 
                                               "econ_activity",
                                               "social_class", 
                                               "marital_status"), "_", x)
                                    }),
                                    cens = paste0("cens_mortality_", 1:31),
                                    compete = paste0("implausible_mortality_", 1:31),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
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
                                    k = 0,
                                    folds = 5)),
 
 # Cancer
 tar_target(results_lmtp_cancer_underground_vs_train_sequential, 
            
            get_survival_curve_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                    trt = paste0("underground_protocol_", 1:25),
                                    outcomes = paste0("cancer_", 1:25),
                                    baseline = c("sex_1", 
                                                 "ethnicity_1",
                                                 "age_1"),
                                    time_vary = lapply(1:25, function(x){
                                      paste0(c("tenure", 
                                               "distance_to_work",
                                               "long_term_illness",
                                               "car_access", 
                                               "econ_activity",
                                               "social_class", 
                                               "marital_status"), "_", x)
                                    }),
                                    cens = paste0("cens_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
                                    estimator = "lmtp_tmle",
                                    learners_outcome = c("SL.ranger",
                                                         "SL.glm",
                                                         "SL.glmnet",
                                                         "SL.mean"),
                                    learners_trt = c("SL.glm",
                                                     "SL.glmnet",
                                                     "SL.mean"),
                                    k = 0,
                                    folds = 5)),
 
 # Plausible cancer
 tar_target(results_lmtp_plausible_cancer_underground_vs_train_sequential, 
            
            get_survival_curve_lmtp(data_underground_train_commuters_multi_wave_lmtp,
                                    trt = paste0("underground_protocol_", 1:25),
                                    outcomes = paste0("plausible_cancer_", 1:25),
                                    baseline = c("sex_1", 
                                                 "ethnicity_1",
                                                 "age_1"),
                                    time_vary = lapply(1:25, function(x){
                                      paste0(c("tenure", 
                                               "distance_to_work",
                                               "long_term_illness",
                                               "car_access", 
                                               "econ_activity",
                                               "social_class", 
                                               "marital_status"), "_", x)
                                    }),
                                    cens = paste0("cens_plausible_cancer_", 1:25),
                                    compete = paste0("mortality_", 1:25),
                                    list_shift = list(static_binary_off,
                                                      static_binary_on),
                                    estimator = "lmtp_tmle",
                                    learners_outcome = c("SL.ranger",
                                                         "SL.glm",
                                                         "SL.glmnet",
                                                         "SL.mean"),
                                    learners_trt = c("SL.glm",
                                                     "SL.glmnet",
                                                     "SL.mean"),
                                    k = 0,
                                    folds = 5)),

### Underground cohort (if manage to figure out treatment rule) ----------------------------------------------------
# Mortality
tar_target(results_lmtp_mortality_underground_sequential,

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp,
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                   outcome = paste0("mortality_", 1:15),
                                   list_shift = list(function(data, trt){data[[trt]]},
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
                                   W = c("sex_1", "ethnicity_1", "age_1"),
                                   L = lapply(c(1,6,11), function(x){
                                     paste0(c("tenure",
                                              "distance_to_work",
                                              "long_term_illness",
                                              "car_access",
                                              "econ_activity",
                                              "social_class",
                                              "marital_status",
                                              "underground_commuter"), "_", x)
                                   }),
                                   C = paste0("cens_mortality_", 1:15),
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

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp,
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                          outcome = paste0("plausible_mortality_", 1:15),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.75
                                                              ifelse(shifted > q_lo, shifted, a_t)
                                                            }),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,6,11), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_commuter"), "_", x)
                                          }),
                                          C = paste0("cens_mortality_", 1:15),
                                          D = paste0("implausible_mortality_", 1:15),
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

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp,
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                          outcome = paste0("cancer_", 1:12),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.75
                                                              ifelse(shifted > q_lo, shifted, a_t)
                                                            }),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,6,11), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_commuter"), "_", x)
                                          }),
                                          C = paste0("cens_cancer_", 1:12),
                                          D = paste0("mortality_", 1:12),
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

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp,
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                          outcome = paste0("plausible_cancer_", 1:12),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.75
                                                              ifelse(shifted > q_lo, shifted, a_t)
                                                            }),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,6,11), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_commuter"), "_", x)
                                          }),
                                          C = paste0("cens_plausible_cancer_", 1:12),
                                          D = paste0("mortality_", 1:12),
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

### IPW balance plot for underground vs. train cohort --------------------------------------------------------------

 tar_target(results_treated_mortality_underground_vs_train_static,
 
            lmtp::lmtp_survival(data_underground_train_commuters_1991_lmtp,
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
                                  "age"),
                                cens = paste0("cens_mortality_", 1:31),
                                shift = static_binary_on,
                                estimator = "lmtp_tmle",
                                learners_outcome = c("SL.glm"
                                ),
                                learners_trt = c("SL.glm",
                                                 "SL.glmnet",
                                                 "SL.mean"
                                ),
                                folds = 5)
            ),
 
 tar_target(results_untreated_mortality_underground_vs_train_static,
 
            lmtp::lmtp_survival(data_underground_train_commuters_1991_lmtp,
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
                                             "age"),
                                cens = paste0("cens_mortality_", 1:31),
                                shift = static_binary_off,
                                estimator = "lmtp_tmle",
                                learners_outcome = c("SL.glm"
                                ),
                                learners_trt = c("SL.glm",
                                                 "SL.glmnet",
                                                 "SL.mean"
                                ),
                                folds = 5)
 ),
 
 tar_target(data_underground_train_commuters_1991_lmtp_ipw,
 
            data_underground_train_commuters_1991_lmtp %>%
 
              dplyr::mutate(ipw_treated = results_treated_mortality_underground_vs_train_static[[1]][["density_ratios"]][,1],
                     ipw_untreated = results_untreated_mortality_underground_vs_train_static[[1]][["density_ratios"]][,1],
                     ipw = if_else(underground == 1, ipw_treated, ipw_untreated))
 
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
                                                                                                  "age")) %>%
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
                                              "age"),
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
                                     "age"),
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
                                              "age"),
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
                                     "age"),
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
                                              "age")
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
                                     "age")
   ),
   boot_data_underground_train_commuters_1991_lmtp
 ),
 
 # Join bootstrap pointwise CIs to main results
 tar_target(results_survival_curve_mortality_underground_vs_train_static_unweighted,
            
            list(
            "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_unweighted %>% 
              
              dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(underground, t)) %>%
              
              dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_unweighted, by = c("t", "underground")),
            
            "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_unweighted %>% 
              
              dplyr::select(underground, t, surv, tar_seed) %>% 
              
              tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
              
              dplyr::mutate(surv_diff = surv_1 - surv_0) %>% 
              
              dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%
              
              dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_unweighted %>%
                                 
                                 dplyr::select(underground, t, surv) %>% 
                                 
                                 tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
                                 
                                 dplyr::mutate(surv_diff = surv_1 - surv_0), by = "t") %>%
              
              dplyr::select(-c(surv_1, surv_0))
            )
            ),
 
 tar_target(results_survival_curve_mortality_underground_vs_train_static_ipw,
            
            list(
              "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_ipw %>% 
                
                dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(underground, t)) %>%
                
                dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_ipw, by = c("t", "underground")),
              
              "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_ipw %>% 
                
                dplyr::select(underground, t, surv, tar_seed) %>% 
                
                tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
                
                dplyr::mutate(surv_diff = surv_1 - surv_0) %>% 
                
                dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%
                
                dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_ipw %>%
                                   
                                   dplyr::select(underground, t, surv) %>% 
                                   
                                   tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
                                   
                                   dplyr::mutate(surv_diff = surv_1 - surv_0), by = "t") %>%
                
                dplyr::select(-c(surv_1, surv_0))
            )
 ),
 
 tar_target(results_survival_curve_mortality_underground_vs_train_static_g_formula,
            
            list(
              "survival_curves" = boot_results_survival_curve_mortality_underground_vs_train_static_g_formula %>% 
                
                dplyr::summarise(conf.low = quantile(surv, 0.025), conf.high = quantile(surv, 0.975), .by = c(underground, t)) %>%
                
                dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_g_formula, by = c("t", "underground")),
              
              "survival_diff" = boot_results_survival_curve_mortality_underground_vs_train_static_g_formula %>% 
                
                dplyr::select(underground, t, surv, tar_seed) %>% 
                
                tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
                
                dplyr::mutate(surv_diff = surv_1 - surv_0) %>% 
                
                dplyr::summarise(conf.low = quantile(surv_diff, 0.025), conf.high = quantile(surv_diff, 0.975), .by = t) %>%
                
                dplyr::left_join(main_results_survival_curve_mortality_underground_vs_train_static_g_formula %>%
                                   
                                   dplyr::select(underground, t, surv) %>% 
                                   
                                   tidyr::pivot_wider(names_from = underground, values_from = surv, names_prefix = "surv_") %>% 
                                   
                                   dplyr::mutate(surv_diff = surv_1 - surv_0), by = "t") %>%
                
                dplyr::select(-c(surv_1, surv_0))
            )
 ),
 
 # Make plots of results from unweighted + IPW + g-formula analysis
 
 tar_target(plot_survival_curve_unweighted_mortality_underground_vs_train_static,
            
            make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_unweighted,
                                     time_var = t,
                                     outcome_var = surv,
                                     group_var = underground,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("0" = "Train",
                                                    "1" = "Underground")) + 
              labs(y = "") +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Unweighted", 
                       hjust = 0,
                       vjust = 0,
                       size = 4)
            ),
 
 tar_target(plot_survival_curve_ipw_mortality_underground_vs_train_static,
            
            make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_ipw,
                                     time_var = t,
                                     outcome_var = surv,
                                     group_var = underground,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("0" = "Train",
                                                    "1" = "Underground")) + 
                                       labs(x = "",
                                            y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "IPW", 
                       hjust = 0,
                       vjust = 0,
                       size = 4)
 ),
 
 tar_target(plot_survival_curve_g_formula_mortality_underground_vs_train_static,
            
            make_plot_survival_curve(results = results_survival_curve_mortality_underground_vs_train_static_g_formula,
                                     time_var = t,
                                     outcome_var = surv,
                                     group_var = underground,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("0" = "Train",
                                                    "1" = "Underground")) + 
              labs(x = "",
                   y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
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
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              ggtitle("Survival probability") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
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
              ggtitle("Survival probability difference") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank())
 ),
# 
# ### LOCO analysis for static mortality curves ----------------------------------------------------------------------
# 
# # Get results for specific LOO covariates -------------------------------------------------------------------------
# 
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
                                                             "age"),
                                                cens = paste0("cens_mortality_", 1:31),
                                                list_shift = list(static_binary_off,
                                                                  static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "age"),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                              "pm25_a_mid"#,
                                              #"age"
                                              ),
                                            cens = paste0("cens_mortality_", 1:31),
                                            list_shift = list(static_binary_off,
                                                              static_binary_on),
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
                                 list(results_lmtp_mortality_underground_vs_train_static, "none")))),
# 
# ### Underground cohort - filter on timewalk variable ---------------------------------------------------------------
# # Mortality
tar_target(results_timewalk_lmtp_mortality_underground_static,

           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp %>%
                                     filter(qual_timewalk == 1,
                                            distance_to_work != ">30km",
                                            !econ_activity %in% c("Student",
                                                                  "Other active")), # Small counts
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:15),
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
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp %>%
                                            filter(qual_timewalk_1 == 1,
                                                    distance_to_work_1 != ">30km",
                                                    !econ_activity_1 %in% c("Student",
                                                                          "Other active"),
                                                   is.na(tenure_11) | tenure_11 != "Other",
                                                   is.na(tenure_6) | tenure_6 != "Other",
                                                   is.na(social_class_11) | social_class_11 != "Unskilled",
                                                   marital_status_1 != "Widowed/surviving partner"),
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                          outcome = paste0("mortality_", 1:15),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.75
                                                              ifelse(shifted > q_lo, shifted, a_t)
                                                            }),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,6,11), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_commuter"), "_", x)
                                          }),
                                          C = paste0("cens_mortality_", 1:15),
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

           get_survival_curve_lmtp(data_underground_commuters_1991_lmtp %>%
                                     filter(qual_timewalk == 1,
                                            distance_to_work != ">30km",
                                            !econ_activity %in% c("Student",
                                                                  "Other active")),
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("cancer_", 1:12),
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
                                                "age"),
                                   cens = paste0("cens_cancer_", 1:12),
                                   compete = paste0("mortality_", 1:12),
                                   list_shift = list(NULL,
                                                     function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     }),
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

           get_survival_curve_sparse_lmtp(data = data_underground_commuters_multi_wave_lmtp %>%
                                            filter(qual_timewalk_1 == 1,
                                                   distance_to_work_1 != ">30km",
                                                   !econ_activity_1 %in% c("Student",
                                                                           "Other active"),
                                                   is.na(tenure_11) | tenure_11 != "Other",
                                                   is.na(tenure_6) | tenure_6 != "Other",
                                                   is.na(social_class_11) | social_class_11 != "Unskilled",
                                                   marital_status_1 != "Widowed/surviving partner"),
                                          wave_times = c(1,6,11),
                                          A = c("cumulative_pm25_tfl_1", 
                                                "cumulative_pm25_tfl_6",
                                                "cumulative_pm25_tfl_11"),
                                          outcome = paste0("cancer_", 1:12),
                                          list_shift = list(function(data, trt){data[[trt]]},
                                                            function(data, trt){
                                                              a_t <- data[[trt]]
                                                              dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                              q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                              shifted <- a_t * 0.75
                                                              ifelse(shifted > q_lo, shifted, a_t)
                                                            }),
                                          W = c("sex_1", "ethnicity_1", "age_1"),
                                          L = lapply(c(1,6,11), function(x){
                                            paste0(c("tenure",
                                                     "distance_to_work",
                                                     "long_term_illness",
                                                     "car_access",
                                                     "econ_activity",
                                                     "social_class",
                                                     "marital_status",
                                                     "underground_commuter"), "_", x)
                                          }),
                                          C = paste0("cens_cancer_", 1:12),
                                          D = paste0("mortality_", 1:12),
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
           
           lmtp_survival(data = data_underground_commuters_1991_lmtp, 
                                   trt = "cumulative_pm25_tfl",
                                   outcomes = paste0("mortality_", 1:15),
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
                                                "age"),
                                   cens = paste0("cens_mortality_", 1:15),
                                   shift = function(data, trt){
                                                       a_t <- data[[trt]]
                                                       dtw <- data[[sub("cumulative_pm25_tfl", "distance_to_work", trt)]]
                                                       q_lo <- ave(a_t, dtw, FUN = function(x) quantile(x, 0.05, na.rm = T))
                                                       shifted <- a_t * 0.75
                                                       ifelse(shifted > q_lo, shifted, a_t)
                                                     },
                                   estimator = "lmtp_tmle",
                                   learners_outcome = c("SL.mean"
                                   ),
                                   learners_trt = c("SL.ranger",
                                                    "SL.glm",
                                                    "SL.glmnet",
                                                    "SL.mean"
                                   ),
                                   folds = 5)),

tar_target(plot_hist_density_ratios_underground_static,
           
           ggplot() + 
             
             geom_histogram(
               aes(
                 x = results_shifted_underground_mortality_static[[1]][["density_ratios"]][which(results_shifted_underground_mortality_static[[1]][["density_ratios"]][,1] > 0),1]
                 ),
               colour = "white",
               fill = "#0072B2",
               alpha = 0.5
               ) + 
             plot_opts +
             labs(x = "Density ratio",
                  y = "")
           ),

# ####################################################################################################################
# ### MAKE PLOTS OF SURVIVAL CURVES ##################################################################################
# ####################################################################################################################
# 
# ### Static analysis, tube vs. train --------------------------------------------------------------------------------
 tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static,
            
            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_static,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              ggtitle("Survival probability") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Mortality - static", 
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
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Cancer - static", 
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
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(y = "", 
                   x = "") +
              ggtitle("Survival probability") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Plausible mortality - static", 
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
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground"))+
              labs(x = "",
                   y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Plausible cancer - static", 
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
              ggtitle("Survival probability difference") +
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
              ggtitle("Survival probability difference") +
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
# 
# ### Sequential analysis, tube vs. train ----------------------------------------------------------------------------
 tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_sequential,
            
            make_plot_survival_curve(results = results_lmtp_mortality_underground_vs_train_sequential,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Mortality - sequential", 
                       hjust = 0,
                       vjust = 0,
                       size = 4)
 ),
 
 tar_target(plot_survival_curve_lmtp_cancer_underground_vs_train_sequential,
            
            make_plot_survival_curve(results = results_lmtp_cancer_underground_vs_train_sequential,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "Time",
                   y = "") +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Cancer - sequential", 
                       hjust = 0,
                       vjust = 0,
                       size = 4)
 ),
 
 tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_vs_train_sequential,
            
            make_plot_survival_curve(results = results_lmtp_plausible_mortality_underground_vs_train_sequential,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              theme(axis.title.x = element_blank(),
                    axis.text.x = element_blank(),
                    axis.ticks.x = element_blank()) +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Plausible mortality - sequential", 
                       hjust = 0,
                       vjust = 0,
                       size = 4)
 ),
 
 tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential,
            
            make_plot_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_sequential,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "Time",
                   y = "") +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Plausible cancer - sequential", 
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
                   x = "Time")
 ),
 
 tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_vs_train_sequential,
            
            make_plot_diff_survival_curve(results = results_lmtp_plausible_cancer_underground_vs_train_sequential,
                                          time_var = time,
                                          outcome_var = estimate,
                                          conf_low_var = conf.low,
                                          conf_high_var = conf.high) +
              labs(y = "",
                   x = "Time")
 ),

### Static analysis, tube cohort -----------------------------------------------------------------------------------
tar_target(plot_survival_curve_lmtp_mortality_underground_static,
           
           results_lmtp_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                          time = as.numeric(time),
                          time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Mortality - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_static,
           
           results_lmtp_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Cancer - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_mortality_underground_static,
           
           results_lmtp_plausible_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Plausible mortality - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_plausible_cancer_underground_static,
           
           results_lmtp_plausible_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Plausible cancer - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static,
           
           results_lmtp_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival probability difference") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_plausible_mortality_underground_static,
           
           results_lmtp_plausible_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival probability difference") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_static,
           
           results_lmtp_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "")
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_static,
           
           results_lmtp_plausible_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) + 
             labs (y = "")
),

tar_target(plot_survival_curve_lmtp_mortality_underground_sequential,
           
           results_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
            make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Mortality - sequential", 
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
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Cancer - sequential", 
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
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Plausible mortality - sequential", 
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
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Plausible cancer - sequential", 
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
             ggtitle("Survival probability difference") +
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
             ggtitle("Survival probability difference") +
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
             labs(y = "")
),

tar_target(plot_diff_survival_curve_lmtp_plausible_cancer_underground_sequential,
           
           results_lmtp_plausible_cancer_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) + 
             labs (y = "")
),

### Survival curves by sex -----------------------------------------------------------------------------------------

 tar_target(plot_survival_curve_lmtp_mortality_underground_vs_train_static_by_sex,
            
            make_plot_survival_curve_by_sex(results_male = results_lmtp_mortality_underground_vs_train_static_male,
                                            results_female = results_lmtp_mortality_underground_vs_train_static_female,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) + 
              labs(x = "",
                   y = "Survival\nprobability") +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Mortality - underground vs. train", 
                       hjust = 0,
                       vjust = 0,
                       size = 4) +
              theme(axis.text.x = element_blank(),
                    axis.title.x = element_blank(),
                    axis.ticks.x = element_blank())
 ),
 
 tar_target(plot_survival_curve_lmtp_cancer_underground_vs_train_static_by_sex,
            
            make_plot_survival_curve_by_sex(results_male = results_lmtp_cancer_underground_vs_train_static_male,
                                            results_female = results_lmtp_cancer_underground_vs_train_static_female,
                                     time_var = time,
                                     outcome_var = estimate,
                                     group_var = mtp_id,
                                     conf_low_var = conf.low,
                                     conf_high_var = conf.high,
                                     mtp_labels = c("1" = "Train",
                                                    "2" = "Underground")) +
              labs(x = "",
                   y = "") +
              annotate("text",
                       x = 1, 
                       y = 0.72, 
                       label = "Cancer - underground vs. train", 
                       hjust = 0,
                       vjust = 0,
                       size = 4) +
              theme(axis.text = element_blank(),
                    axis.title = element_blank(),
                    axis.ticks = element_blank())
 ),

tar_target(plot_survival_curve_lmtp_mortality_underground_static_by_sex,
           
           make_plot_survival_curve_by_sex(results_male = results_lmtp_mortality_underground_static_male %>%
                                             map_at(1, ~ mutate(.x, 
                                                                time = as.numeric(time),
                                                                time = 2 * time + (time == max(time)))),
                                           results_female = results_lmtp_mortality_underground_static_female %>%
                                             map_at(1, ~ mutate(.x, 
                                                                time = as.numeric(time),
                                                                time = 2 * time + (time == max(time)))),
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Mortality - underground", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_static_by_sex,
           
           make_plot_survival_curve_by_sex(results_male = results_lmtp_cancer_underground_static_male %>%
                                             map_at(1, ~ mutate(.x, 
                                                                time = as.numeric(time),
                                                                time = 2 * time + (time == max(time)))),
                                           results_female = results_lmtp_cancer_underground_static_female %>%
                                             map_at(1, ~ mutate(.x, 
                                                                time = as.numeric(time),
                                                                time = 2 * time + (time == max(time)))),
                                    time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) + 
             labs(y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Cancer - underground", 
                      hjust = 0,
                      vjust = 0,
                      size = 4) +
             theme(axis.text.y = element_blank(),
                   axis.title.y = element_blank(),
                   axis.ticks.y = element_blank())
),

### Plots for timewalk filter --------------------------------------------------------------------------------------

tar_target(plot_survival_curve_lmtp_mortality_underground_static_timewalk,
           
           results_timewalk_lmtp_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Mortality - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_survival_curve_lmtp_cancer_underground_static_timewalk,
           
           results_timewalk_lmtp_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_survival_curve(time_var = time,
                                    outcome_var = estimate,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Cancer - static", 
                      hjust = 0,
                      vjust = 0,
                      size = 4)
),

tar_target(plot_diff_survival_curve_lmtp_mortality_underground_static_timewalk,
           
           results_timewalk_lmtp_mortality_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(x = "",
                  y = "") + 
             ggtitle("Survival probability difference") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank())
),

tar_target(plot_diff_survival_curve_lmtp_cancer_underground_static_timewalk,
           
           results_timewalk_lmtp_cancer_underground_static %>%
             map_at(1, ~ mutate(.x, 
                                time = as.numeric(time),
                                time = 2 * time + (time == max(time)))) %>%
           
           make_plot_diff_survival_curve(time_var = time,
                                         outcome_var = estimate,
                                         conf_low_var = conf.low,
                                         conf_high_var = conf.high) +
             labs(y = "")
),

tar_target(plot_survival_curve_lmtp_mortality_underground_sequential_timewalk,
           
           results_timewalk_lmtp_mortality_underground_sequential %>%
             map(~ mutate(.x, time = 2 * time + (time == max(time)))) %>%
             make_plot_survival_curve(time_var = time,
                                    outcome_var = survival,
                                    group_var = mtp_id,
                                    conf_low_var = conf.low,
                                    conf_high_var = conf.high,
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "",
                  y = "") +
             ggtitle("Survival probability") +
             theme(axis.title.x = element_blank(),
                   axis.text.x = element_blank(),
                   axis.ticks.x = element_blank()) +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Mortality - sequential", 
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
                                    mtp_labels = c("1" = expression("True cumulative PM"[2.5]),
                                                   "2" = expression("Shift intervention"))) +
             labs(x = "Time",
                  y = "") +
             annotate("text",
                      x = 1, 
                      y = 0.72, 
                      label = "Cancer - sequential", 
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
             ggtitle("Survival probability difference") +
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
             labs(y = "")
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
              ggsave("For publication/Main/figure_3.png", ., width = 8, height = 8, dpi = 700)),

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
             ggsave("For publication/Main/figure_4.png", ., width = 8, height = 8, dpi = 700)),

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
              ggsave("For publication/Supplementary/figure_1.png", ., width = 8, height = 8, dpi = 700)),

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
             ggsave("For publication/Supplementary/figure_2.png", ., width = 8, height = 8, dpi = 700)),

 tar_target(patchwork_survival_curves_lmtp_by_sex_static,
            
            (make_patchwork_plot(list = list(plot_survival_curve_lmtp_mortality_underground_vs_train_static_by_sex,
                                             plot_survival_curve_lmtp_cancer_underground_vs_train_static_by_sex,
                                             plot_survival_curve_lmtp_mortality_underground_static_by_sex,
                                             plot_survival_curve_lmtp_cancer_underground_static_by_sex),
                                 legend_position = "bottom",
                                 guides = "collect",
                                 ncol = 2)) %>%
              ggsave("For publication/Supplementary/figure_3.png", ., width = 8, height = 8, dpi = 700)
            ),

### Robustness checks ---------------------------------------------------------------------------------------------

 tar_target(plot_diff_survival_curve_lmtp_mortality_underground_vs_train_static_loco,
            
            (purrr::map(results_loco_lmtp_mortality_underground_vs_train_static, 
                       ~ dplyr::mutate(.x, loo_covariate = if_else(loo_covariate == "pm25_a_mid", "Ambient PM2.5", loo_covariate)) %>%
                         dplyr::mutate(loo_covariate = forcats::fct_relevel(
                           as.factor(
                             stringr::str_to_title(
                               str_replace_all(loo_covariate, "_", " ")
                             )
                           ), 
                           "None",
                           after = Inf) 
                         ) 
            ) %>%
              
              make_plot_diff_survival_curve(time_var = time,
                                            outcome_var = estimate, 
                                            conf_low_var = conf.low, 
                                            conf_high_var = conf.high) + 
              facet_wrap(~loo_covariate)) %>%
              ggsave("For publication/Main/figure_5.png", ., width = 8, height = 8, dpi = 700)),
# 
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
             ggsave("For publication/Supplementary/figure_4.png", ., width = 8, height = 8, dpi = 700)
           ),
# 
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
              ggsave("For publication/Supplementary/figure_5.png", ., width = 8, height = 8, dpi = 700)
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
# 
#   ### Tube vs. train, 1991
# 
#   # 'Love' plot of covariate balance in unweighted/weighted sample
   tar_target(love_plot_data_underground_train_commuters_1991_ipw,
   
              (love.plot(underground ~ sex + ethnicity + tenure + distance_to_work +
                           long_term_illness + car_access + econ_activity
                         + social_class + marital_status + pm25_a_mid + age,
                         data = data_underground_train_commuters_1991_lmtp_ipw,
                         treat = data_underground_train_commuters_1991_lmtp_ipw$underground,
                         weights = data_underground_train_commuters_1991_lmtp_ipw$ipw,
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
                                       "distance_to_work_0-4km" = "0-4km",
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
                       legend.text = element_text(size = 12))) %>%
                
                ggsave("For publication/Supplementary/figure_6.png", ., width = 8, height = 8, dpi = 700),
              deployment = "main"
   ),
# 
#   ### Tube vs. train, 2001
# 
#   # 'Love' plot of covariate balance in unweighted/weighted sample
#   tar_target(love_plot_data_underground_train_commuters_ipw_multi_wave_2001,
# 
#              (love.plot(underground_2001 ~ sex_2001 + ethnicity_2001 + tenure_2001 + distance_to_work_2001 +
#                           long_term_illness_2001 + car_access_2001 + econ_activity_2001
#                         + social_class_2001 + marital_status_2001 + pm25_a_mid_2001 + age_2001 + transit_1991,
#                         data = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2001)),
#                         treat = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2001))$underground,
#                         weights = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2001))$ipw_2001 * dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2001))$ipw_1991,
#                         binary = "std",
#                         thresholds = c(m = 0.05),
#                         var.names = c("sex_2001_Male" = "Sex: Male",
#                                       "ethnicity_2001_White" = "Ethnicity: White",
#                                       "ethnicity_2001_Asian" = "Asian",
#                                       "ethnicity_2001_Black" = "Black",
#                                       "ethnicity_2001_Mixed" = "Mixed",
#                                       "ethnicity_2001_Other" = "Other ethnicity",
#                                       "tenure_2001_Owner occupier" = "Tenure: Owner occupier",
#                                       "tenure_2001_Private rent" = "Private rent",
#                                       "tenure_2001_Social rent" = "Social rent",
#                                       "tenure_2001_Other" = "Other tenure",
#                                       "distance_to_work_2001_<2km" = "Distance to work: <2km",
#                                       "distance_to_work_2001_2-4km" = "2-4km",
#                                       "distance_to_work_2001_5-9km" = "5-9km",
#                                       "distance_to_work_2001_10-19km" = "10-19km",
#                                       "distance_to_work_2001_20-29km" = "20-29km",
#                                       "distance_to_work_2001_30-39km" = "30-39km",
#                                       "distance_to_work_2001_>40km" = ">40km",
#                                       "distance_to_work_2001_Other" = "Other distance to work",
#                                       "long_term_illness_2001" = "Long-term illness",
#                                       "car_access_2001" = "Car access",
#                                       "econ_activity_2001_Employed - Full time" = "Employed - Full time",
#                                       "econ_activity_2001_Employed - Part time" = "Employed - Part time",
#                                       "econ_activity_2001_Self employed" = "Self-employed",
#                                       "econ_activity_2001_Student" = "Student",
#                                       "econ_activity_2001_Other active" = "Other active",
#                                       "econ_activity_2001_Inactive" = "Inactive",
#                                       "social_class_2001_Professional" = "Social class: Professional",
#                                       "social_class_2001_Managerial/technical" = "Managerial/technical",
#                                       "social_class_2001_Skilled - non-manual" = "Skilled - non-manual",
#                                       "social_class_2001_Skilled - manual" = "Skilled - manual",
#                                       "social_class_2001_Partly skilled" = "Partly skilled",
#                                       "social_class_2001_Unskilled" = "Unskilled",
#                                       "marital_status_2001_Single" = "Marital Status: Single",
#                                       "marital_status_2001_Married/civil partnership" = "Married/civil partnership",
#                                       "marital_status_2001_Divorced/separated" = "Divorced/separated",
#                                       "marital_status_2001_Widowed/surviving partner" = "Widowed/surviving partner",
#                                       "pm25_a_mid_2001" = "Ambient PM2.5",
#                                       "age_2001" = "Age",
#                                       "transit_1991_Underground" = "Underground commuter 1991"),
#                         sample.names = c("Unweighted", "Weighted")) +
# 
#                 scale_colour_manual(values = cbb_palette) +
# 
#                 ggtitle("Covariate balance - Underground vs. train cohort, 2001") +
# 
#                 plot_opts +
# 
#                 theme(legend.position = "right")) %>%
# 
#                ggsave("Output/Figures/IPW diagnostics/love_plot_data_underground_train_commuters_2001_ipw.png", ., width = 8, height = 8, create.dir = TRUE),
#              format = "file",
#              deployment = "main"
#   ),
# 
#   ### Tube vs. train, 2011
# 
#   # 'Love' plot of covariate balance in unweighted/weighted sample
#   tar_target(love_plot_data_underground_train_commuters_ipw_multi_wave_2011,
# 
#              (love.plot(underground_2011 ~ sex_2011 + ethnicity_2011 + tenure_2011 + distance_to_work_2011 +
#                           long_term_illness_2011 + car_access_2011 + econ_activity_2011
#                         + social_class_2011 + marital_status_2011 + pm25_a_mid_2011 + age_2011 + transit_1991 + transit_2001,
#                         data = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2011)),
#                         treat = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2011))$underground,
#                         weights = dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2011))$ipw_2011 * dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2011))$ipw_2001 * dplyr::filter(data_underground_train_commuters_multi_wave_ipw, !is.na(ipw_2011))$ipw_1991,
#                         binary = "std",
#                         thresholds = c(m = 0.05),
#                         var.names = c("sex_2011_Male" = "Sex: Male",
#                                       "ethnicity_2011_White" = "Ethnicity: White",
#                                       "ethnicity_2011_Asian" = "Asian",
#                                       "ethnicity_2011_Black" = "Black",
#                                       "ethnicity_2011_Mixed" = "Mixed",
#                                       "ethnicity_2011_Other" = "Other ethnicity",
#                                       "tenure_2011_Owner occupier" = "Tenure: Owner occupier",
#                                       "tenure_2011_Private rent" = "Private rent",
#                                       "tenure_2011_Social rent" = "Social rent",
#                                       "tenure_2011_Other" = "Other tenure",
#                                       "distance_to_work_2011_<2km" = "Distance to work: <2km",
#                                       "distance_to_work_2011_2-4km" = "2-4km",
#                                       "distance_to_work_2011_5-9km" = "5-9km",
#                                       "distance_to_work_2011_10-19km" = "10-19km",
#                                       "distance_to_work_2011_20-29km" = "20-29km",
#                                       "distance_to_work_2011_30-39km" = "30-39km",
#                                       "distance_to_work_2011_>40km" = ">40km",
#                                       "distance_to_work_2011_Other" = "Other distance to work",
#                                       "long_term_illness_2011" = "Long-term illness",
#                                       "car_access_2011" = "Car access",
#                                       "econ_activity_2011_Employed - Full time" = "Employed - Full time",
#                                       "econ_activity_2011_Employed - Part time" = "Employed - Part time",
#                                       "econ_activity_2011_Self employed" = "Self-employed",
#                                       "econ_activity_2011_Student" = "Student",
#                                       "econ_activity_2011_Other active" = "Other active",
#                                       "econ_activity_2011_Inactive" = "Inactive",
#                                       "social_class_2011_Professional" = "Social class: Professional",
#                                       "social_class_2011_Managerial/technical" = "Managerial/technical",
#                                       "social_class_2011_Skilled - non-manual" = "Skilled - non-manual",
#                                       "social_class_2011_Skilled - manual" = "Skilled - manual",
#                                       "social_class_2011_Partly skilled" = "Partly skilled",
#                                       "social_class_2011_Unskilled" = "Unskilled",
#                                       "marital_status_2011_Single" = "Marital Status: Single",
#                                       "marital_status_2011_Married/civil partnership" = "Married/civil partnership",
#                                       "marital_status_2011_Divorced/separated" = "Divorced/separated",
#                                       "marital_status_2011_Widowed/surviving partner" = "Widowed/surviving partner",
#                                       "pm25_a_mid_2011" = "Ambient PM2.5",
#                                       "age_2011" = "Age",
#                                       "transit_1991_Underground" = "Underground commuter 1991",
#                                       "transit_2001_Underground" = "Underground commuter 2001"),
#                         sample.names = c("Unweighted", "Weighted")) +
# 
#                 scale_colour_manual(values = cbb_palette) +
# 
#                 ggtitle("Covariate balance - Underground vs. train cohort, 2011") +
# 
#                 plot_opts +
# 
#                 theme(legend.position = "right")) %>%
# 
#                ggsave("Output/Figures/IPW diagnostics/love_plot_data_underground_train_commuters_2011_ipw.png", ., width = 8, height = 8, create.dir = TRUE),
#              format = "file",
#              deployment = "main"
#   ),
# 
#   # Covariate balance density plots - age + ambient PM2.5 exposure
#   tar_target(plot_density_age_unweighted, data_underground_train_commuters_1991_ipw %>%
# 
#                ggplot(aes(x = age, fill = underground)) +
#                geom_density(alpha = 0.5, colour = NA) +
#                plot_opts +
#                scale_fill_manual(values = cbb_palette) +
#                labs(x = "Age",
#                     y = "Unweighted"),
#              deployment = "main"
#   ),
# 
#   tar_target(plot_density_age_weighted, data_underground_train_commuters_1991_ipw %>%
# 
#                ggplot(aes(x = age, fill = underground, weight = ipw)) +
#                geom_density(alpha = 0.5, colour = NA) +
#                plot_opts +
#                scale_fill_manual(values = cbb_palette) +
#                labs(x = "Age",
#                     y = "Weighted"),
#              deployment = "main"
#   ),
# 
#   tar_target(plot_density_pm25_a_mid_unweighted, data_underground_train_commuters_1991_ipw %>%
# 
#                ggplot(aes(x = pm25_a_mid, fill = underground)) +
#                geom_density(alpha = 0.5, colour = NA) +
#                plot_opts +
#                scale_fill_manual(values = cbb_palette) +
#                labs(x = expression(bold("Ambient"~PM[2.5]~"exposure")),
#                     y = ""),
#              deployment = "main"
#   ),
# 
#   tar_target(plot_density_pm25_a_mid_weighted, data_underground_train_commuters_1991_ipw %>%
# 
#                ggplot(aes(x = pm25_a_mid, fill = underground, weight = ipw)) +
#                geom_density(alpha = 0.5, colour = NA) +
#                plot_opts +
#                scale_fill_manual(values = cbb_palette) +
#                labs(x = expression(bold("Ambient"~PM[2.5]~"exposure")),
#                     y = ""),
#              deployment = "main"
#   ),
# 
#   tar_target(patchwork_covariate_distribution_balance, make_patchwork_plot(list = list(plot_density_age_unweighted,
#                                                                            plot_density_age_weighted,
#                                                                            plot_density_pm25_a_mid_unweighted,
#                                                                            plot_density_pm25_a_mid_weighted),
#                                                                            ncol = 2,
#                                                                            title = "Distribution of continuous covariates - unweighted and weighted cohort",
#                                                                            guides = "collect",
#                                                                            legend_position = "bottom") %>%
# 
#                ggsave("Output/Figures/IPW diagnostics/patchwork_covariate_distribution_balance.png", ., width = 8, height = 8, dpi = 700),
#              deployment = "main"
#              ),

    # Make plot comparing true vs. shifted exposure density in underground cohort
    tar_target(plot_density_exposure_shifted_vs_true_underground,
               
               data_underground_commuters_1991 %>% dplyr::mutate(q_lo = ave(cumulative_pm25_tfl, distance_to_work, FUN = function(x) quantile(x, 0.05, na.rm = T)), 
                                                                 cumulative_pm25_tfl_True = cumulative_pm25_tfl,  
                                                                 cumulative_pm25_tfl_Shifted = if_else(cumulative_pm25_tfl * 0.9 > q_lo, cumulative_pm25_tfl * 0.9, cumulative_pm25_tfl)) %>%
                 
                 select(cumulative_pm25_tfl_True, cumulative_pm25_tfl_Shifted) %>%
                 
                 tidyr::pivot_longer(everything(), names_prefix = "cumulative_pm25_tfl_") %>%
                 
                 ggplot() +
                 
                 geom_density(aes(x = value, group = name, colour = name, fill = name), alpha = 0.2) +
                 
                 plot_opts +
                 
                 scale_fill_manual(values = cbb_palette) +
                 
                 scale_colour_manual(values = cbb_palette) +
                 
                 labs(y = "",
                      x = expression(bold(Cumulative~PM[2.5]~exposure))) + 
                 
                 theme(legend.title = element_blank())
               ),

tar_target(patchwork_diagnostics_underground_cohort,
           
           (make_patchwork_plot(list = list(plot_density_exposure_shifted_vs_true_underground,
                                           plot_hist_density_ratios_underground_static),
                               ncol = 1)) %>%
             ggsave("For publication/Supplementary/figure_7.png", ., width = 8, height = 8, dpi = 700)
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
                             plausible_cancer_at_censor = as.factor(plausible_cancer_at_censor)) %>%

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
                                        marital_status = "Marital status",
                                        pm25_a_mid = "Estimated ambient PM2.5",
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
  tar_target(tbl_descriptives_by_pm25_bin_1991, data_underground_commuters_1991 %>%

               # Generate cumulative PM2.5 exposure quintiles for table
               dplyr::mutate(cumulative_pm25_tfl_quintile = ntile(cumulative_pm25_tfl, 5)) %>%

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
             format = "file",
             deployment = "main"
             ),
# 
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
               gtsave("For publication/Supplementary/Table_2.docx"))
 )