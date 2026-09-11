### Name: clean_data_ons_ls
### Description: Script to clean raw ONS-LS data
### Author: CK
### Date created: 30-05-2025
### Date last modified: 30-05-2025

# Comments ---------------------------------------------------------------------

# Data cleaning script

# Function ---------------------------------------------------------------------

# @ param `data_raw` - tibble of raw ONS-LS to clean

clean_data_ons_ls <- function(data_raw){
  
  # Extract most recent year of death recorded - deaths beyond this year are censored
  censor_death_date <- max(pull(data_raw, deyrbde), na.rm = TRUE)
  
  # Extract most recent year of recorded cancer - set to 2015 since fewer than 10 instances
  # of cancer in 2016 onwards
  censor_cancer_date <- 2015
  
  # Generate ICD9 / ICD10 list of codes for cancers plausibly caused by air pollution
  list_plausible_cancer_codes_icd9 <- c("140", "141", "142", "143", "144", "145", "146",
                                        "147", "148", "149", "150", "151", "153", "154",
                                        "155", "157", "161", "162", "180", "183", "188",
                                        "189", "205")
  
  list_plausible_cancer_codes_icd10 <- c("C00", "C01", "C02", "C03", "C04", "C05", "C06",
                                         "C07", "C08", "C09", "C10", "C11", "C12", "C13",
                                         "C14", "C15", "C16", "C18", "C19", "C20", "C21",
                                         "C22", "C25", "C32", "C33", "C34", "C53", "C56",
                                         "C64", "C65", "C66", "C67", "C92")
  
  # Create sets of relevant variables to keep ----------------------------------
  
  id_var <- "coreno"
  
  age_vars <- c("dobyr",
                "deyrbde",
                "agdc3dde",
                "age9",
                "agep0",
                "agep11")
  
  in_census_vars <- c("hiscen91",
                      "hiscen01",
                      "hiscen11")
  
  geographic_vars <- c("ctyuaea9",
                       "me01_ttwa01cd",
                       "me11_ttwa11cd") # TBD following discussion with Stephan
  
  deprivation_vars <- c("depedh0",
                        "deptnh0",
                        "deprivation11") # Could request deprivation vars for 2001
  
  icd10_vars <- c("ic10ufde",
                  "ic10ude")
  
  icd9_vars <- c("ucde3dde",
                 "icd9ude",
                 "icd9ufde")
  
  cancer_vars <- c("avdyracc", # Year of first cancer 
                   "sicd30cc", # ICD10 site of growth
                   "sidc3cc") # ICD9 site of growth 
  
  ethnicity_vars <- c("ethnic9",
                      "ethp0",
                      "ethgrp11")
  
  housing_tenure_vars <- c("tenure9",
                           "tenh0",
                           "tenh11")
  
  mode_of_transport_vars <- c("transpo9",
                              "mtwp0",
                              "mtwp11")
  
  distance_to_work_vars <- c("wpdtowp9",
                             "dtwp0",
                             "dtwp11")
  
  long_term_illness_vars <- c("ltill9",
                              "illp0",
                              "illp11")
  
  access_to_car_vars <- c("cars9",
                          "cavh0",
                          "cavh11")
  
  economic_activity_vars <- c("alwprim9",
                              "ecop0",
                              "ecop11")
  
  occupation_vars <- c("occ909",
                       "occp0",
                       "occp11")
  
  social_class_vars <- c("sclas9",
                         "sclas0",
                         "rgsc11")
  
  marital_status_vars <- c("marstat9",
                           "mstp0",
                           "mstp11")
  
  # LAD variables
  lad_vars <- c("cyduaea9",
                "ctyuaea9",
                "me01_lad91cdc",
                "me11_lad91cdc")
  
  # Collection of other variables which do not fit neatly into 
  # other categories but may be useful
  other_vars <- c("sex")
  
  # Clean data -----------------------------------------------------------------
  
  data_cleaned <- data_raw %>% 
    
    # Remove observations where 'trace' == 0 (i.e. untraced individuals)
    dplyr::filter(trace != 0) %>%
    
    dplyr::select(
      dplyr::all_of(
        c(id_var,
          age_vars,
          in_census_vars,
          geographic_vars,
          icd10_vars,
          icd9_vars,
          cancer_vars,
          ethnicity_vars,
          housing_tenure_vars,
          mode_of_transport_vars,
          distance_to_work_vars,
          long_term_illness_vars,
          access_to_car_vars,
          economic_activity_vars,
          occupation_vars,
          social_class_vars,
          marital_status_vars,
          lad_vars,
          other_vars)
          )
      ) %>%
    
    # Clean names
    janitor::clean_names() %>%
    
    # Rename columns for year of birth, and year and month of death
    dplyr::rename(
      year_of_birth = dobyr,
      year_of_death = deyrbde,
      age_at_death = agdc3dde,
      year_of_cancer = avdyracc
      ) %>%
    
    # Filter out implausibly early death years (i.e. pre 1991)
    dplyr::filter(year_of_death >= 1991 | is.na(year_of_death)) %>%
    
    # Clean age_of_death variable and create age_at_censor, and dead_at_censor (indicator) variables.
    # If an individual's age at death is negative, set to NA
    # If the `year_of_death` variable is not missing, set `dead_at_censor` == 1
    # If individual was dead at censoring date, set age at censor to NA, otherwise set to
    # maximum censor date minus date of birth plus 1
    # Some individuals had unrealistically high ages, suggesting that their death had not been observed.
    # We deal with this by winsorising age_at_censor to 110. 
    dplyr::mutate(
      age_at_death = if_else(age_at_death %in% c(-3,-9), NA, age_at_death),
      dead_at_censor = if_else(!is.na(year_of_death), 1, 0),
      age_at_censor = if_else(dead_at_censor == 1, age_at_death, censor_death_date - year_of_birth + 1),
      age_at_censor = if_else(age_at_censor > 110, 110, age_at_censor)
    ) %>%
    
    # Generate indicator variables for death between different census waves - by definition, no participant died before 1991
    # The interpretation of these variables is that they are equal to 1 if the individual died in the period between the specified
    # Census wave and the next one (e.g. `died_1991` == 1 indicates that the individual died between 1991 and 2000)
    dplyr::mutate(
      died_1991 = if_else(!is.na(year_of_death) & between(year_of_death, 1991, 2000), 1, 0),
      died_2001 = if_else(!is.na(year_of_death) & between(year_of_death, 2001, 2010), 1, 0),
      died_2011 = if_else(!is.na(year_of_death) & between(year_of_death, 2011, censor_death_date), 1, 0)
    ) %>%
    
  # Generate variables relating to cause of death -------------------------------------------------
  # Note, this code is adapted from Stata code to classify deaths into one of 20 underlying 
  # categories provided by ONS
  
  # Set underlying ICD9/ICD10 causes of death to final underlying causes of death, where final cause of 
  # death different to initial underlying cause
  dplyr::mutate(icd9ude = if_else(!icd9ufde %in% c("", "-8", "-9"), icd9ufde, icd9ude),
         ic10ude = if_else(!ic10ufde %in% c("", "-8", "-9"), ic10ufde, ic10ude)) %>%
    
    # Generate 'udcod' variable to classify underlying causes of death by category
    # (note the 'between' function seems to work with string inputs)
    # Default is NA (still alive)
    dplyr::mutate(udcod = case_when(between(ucde3dde, "410", "414") | between(icd9ude, "410", "4149") | between(ic10ude, "I20", "I259") ~ "Ischaemic heart disease",
                                    between(ucde3dde, "430", "439") | ucde3dde == "674" | between(icd9ude, "4300", "4399") | between(icd9ude, "674", "6749") | between(ic10ude, "I60", "I639") | between(ic10ude, "G463", "G464") ~ "Stroke",
                                    between(ucde3dde, "490", "496") | between(ucde3dde, "460", "489") | between(ucde3dde, "500", "519") | between(icd9ude, "4900", "4969") | between(icd9ude, "4600", "4899") | between(icd9ude, "500", "5199") | str_sub(ic10ude, 1, 1) == "J" ~ "Pulmonary disease",
                                    ucde3dde == "162" | between(icd9ude, "1620", "1629") | ic10ude == "D022" | str_sub(ic10ude, 1, 3) == "C34" ~ "Lung cancer",
                                    between(ucde3dde, "140", "161") | between(ucde3dde, "163", "208") | between(icd9ude, "1400", "1619") | between(icd9ude, "1630", "2089") | (str_sub(ic10ude, 1, 1) == "C" & str_sub(ic10ude, 1, 3) != "C34") ~ "Other cancers",
                                    between(ucde3dde, "001", "139") | between(icd9ude, "001", "1399") | str_sub(ic10ude, 1, 1) %in% c("A", "B") | str_sub(ic10ude, 1, 2) == "H6" ~ "Infectious/parasitic disease",
                                    ucde3dde == "250" | between(icd9ude, "250", "2509") | between(ic10ude, "E10", "E149") ~ "Diabetes",
                                    between(ucde3dde, "530", "569") | between(ucde3dde, "577", "579") | between(icd9ude, "530", "5699") | between(icd9ude, "577", "5799") | between(ic10ude, "K1", "K699") | str_sub(ic10ude, 1, 2) == "K9" ~ "Gastro-intestinal disease",
                                    between(ucde3dde, "570", "576") | between(icd9ude, "570", "5769") | between(ic10ude, "K7", "K899") ~ "Liver disease",
                                    between(ucde3dde, "290", "319") | between(icd9ude, "290", "3199") | str_sub(ic10ude, 1, 1) == "F" ~ "Mental/behavioural",
                                    between(ucde3dde, "740", "759") | between(ucde3dde, "780", "799") | between(icd9ude, "740", "7599") | between(icd9ude, "780", "7999") | str_sub(ic10ude, 1, 1) %in% c("Q", "R") ~ "Abnormalities/lab results",
                                    between(ucde3dde, "710", "739") | between(icd9ude, "710", "7399") | str_sub(ic10ude, 1, 1) == "M" ~ "Muscular disease",
                                    between(ucde3dde, "210", "239") | between(icd9ude, "210", "2399") | str_sub(ic10ude, 1, 1) == "D" ~ "Benign neoplasms",
                                    between(ucde3dde, "320", "389") | between(icd9ude, "320", "3899") | str_sub(ic10ude, 1, 1) == "G" ~ "Nervous system disease",
                                    between(ucde3dde, "580", "629") | between(icd9ude, "580", "6299") | str_sub(ic10ude, 1, 1) == "N" ~ "Genito-urinary disease",
                                    between(ucde3dde, "240", "249") | between(ucde3dde, "251", "259") | between(icd9ude, "240", "2499") | between(icd9ude, "251", "2599") | between(ic10ude, "E00", "E099") | between(ic10ude, "E15", "E999") ~ "Other endocrine disease",
                                    between(ucde3dde, "680", "709") | between(icd9ude, "680", "7099") | str_sub(ic10ude, 1, 1) == "L" ~ "Skin disease",
                                    .default = NA)
           ) %>%
    
    # Create codes for accidents/self harm and other circulatory conditions (which condition on having NA values for udcod based on all other codes)
    dplyr::mutate(udcod = case_when(is.na(udcod) & (between(ucde3dde, "390", "409") | between(ucde3dde, "415", "429") | between(ucde3dde, "439", "459") | between(ucde3dde, "671", "673") | between(icd9ude, "390", "4099") | between(icd9ude, "415", "4299") | between(icd9ude, "439", "4599") | between(icd9ude, "671", "6739") | str_sub(ic10ude, 1, 1) == "I") ~ "Other circulatory",
                             is.na(udcod) & (between(ucde3dde, "800", "999") | str_sub(ucde3dde, 1, 1) == "E" | str_sub(icd9ude, 1, 1) == "E" | str_sub(ic10ude, 1, 1) %in% c("V", "W", "X") | str_sub(ic10ude, 1, 3) == "S72" | between(ic10ude, "Y40", "Y599") | between(ic10ude, "Y600", "Y699")) ~ "Accidents/self-harm",
                             .default = udcod)) %>%
    
    # Set underlying cause of death to 'Other cause' if observed to have died but cause of death NA
    dplyr::mutate(udcod = if_else(is.na(udcod) & !is.na(year_of_death), "Other cause", udcod)) %>%
    
    # Generate indicator variable for dead at censor with cause of death
    # plausibly attributable to underground air pollution
    dplyr::mutate(plausible_dead_at_censor = if_else(udcod %in% c("Ischaemic heart disease",
                                                       "Stroke",
                                                       "Pulmonary disease",
                                                       "Lung cancer",
                                                       "Other cancers",
                                                       "Other circulatory",
                                                       "Nervous system disease"), 1, 0)) %>%
    
    # Create indicator for 'implausible dead at censor' (competing event for plausible dead at censor)
    dplyr::mutate(implausible_dead_at_censor = if_else(dead_at_censor == 1 & plausible_dead_at_censor == 0, 1, 0)) %>%
    
    # Generate indicator variable for cause-specific dead at censor
    dplyr::mutate(respiratory_dead_at_censor = if_else(udcod %in% c("Pulmonary disease",
                                                             "Lung cancer"), 1, 0),
           cardio_dead_at_censor = if_else(udcod %in% c("Ischaemic heart disease",
                                                        "Other circulatory"), 1, 0),
           neuro_dead_at_censor = if_else(udcod %in% c("Stroke",
                                                       "Nervous system disease"), 1, 0)) %>%
    
  # Generate cancer outcome variables ------------------------------------------
  
  # Set year of first cancer to earliest instance of cancer for each individual (accounting for censor date)
  dplyr::mutate(
    year_of_cancer = if_else(year_of_cancer > censor_cancer_date, NA, year_of_cancer)
  ) %>%
  
  # Identify plausible cancer diagnoses
  # Note that use 2015 as censoring data since only handful of diagnoses post-2015
  dplyr::mutate(plausible_cancer = if_else((sidc3cc %in% list_plausible_cancer_codes_icd9 | 
                                      sicd30cc %in% list_plausible_cancer_codes_icd10)
                                    & !is.na(year_of_cancer), 1, 0)) %>%
    
    # Create indicator for any plausible cancer at censor (multiple rows for each person
    # with multiple cancers so cannot just use indicator above)
    dplyr::mutate(plausible_cancer_at_censor = if_else(sum(plausible_cancer, na.rm = TRUE) > 0, 1, 0),
           .by = coreno) %>%
  
    # Generate binary indicator for any cancer diagnoses by censoring date
    # Note that use 2015 as censoring data since only handful of diagnoses post-2015
    dplyr::mutate(
      cancer_at_censor = if_else(!is.na(year_of_cancer), 1, 0)
    ) %>%
    
    dplyr::mutate(
      year_of_first_cancer = min(year_of_cancer),
      .by = coreno
    ) %>%
    
    # Generate indicator variables for cancer diagnosis between census waves
    # As above, the interval is defined as the interval starting with the 
    # Census wave in the year suffix (`cancer_1991` == 1 implies that the individual
    # was diagnosed with cancer between 1991 and 2000)
    dplyr::mutate(
      cancer_1991 = if_else(!is.na(year_of_first_cancer) & between(year_of_first_cancer, 1991, 2000), 1, 0),
      cancer_2001 = if_else(!is.na(year_of_first_cancer) & between(year_of_first_cancer, 2001, 2010), 1, 0),
      cancer_2011 = if_else(!is.na(year_of_first_cancer) & between(year_of_first_cancer, 2011, censor_cancer_date), 1, 0)
    ) %>%
    
  # Generate covariates --------------------------------------------------------
  
    # Rename age vars
    dplyr::mutate(
      age_1991 = age9,
      age_2001 = agep0,
      age_2011 = agep11
    ) %>%
    
    # Indicator for present in Census wave. Retain if single record, usually resident/visitor pair,
    # multiple enumeration, and complex for 1991.
    dplyr::mutate(
      in_census_1991 = if_else(between(hiscen91, 1, 3), 1, 0),
      in_census_2001 = if_else(between(hiscen01, 1, 2), 1, 0),
      in_census_2011 = if_else(between(hiscen11, 1, 2), 1, 0)
    ) %>%
    
    # Geographic vars - at present, binary indicator for whether individual was
    # in London or not. We could explore further breakdown if want to use
    # information from other non-eligible tube users, though this would violate 
    # positivity assumption. For 1991, use county districts. For 2001/2011, 
    # define someone as `in-London` if they are within the London Travel to Work Area 
    # If not in census, set to NA
    dplyr::mutate(
      in_london_1991 = case_when(in_census_1991 == 1 & ctyuaea9 == 1 ~ 1,
                                 in_census_1991 == 1 & ctyuaea9 != 1 ~ 0,
                                 .default = NA),
      in_london_2001 = case_when(in_census_2001 == 1 & me01_ttwa01cd == "E30000082" ~ 1,
                                 in_census_2001 == 1 & me01_ttwa01cd != "E30000082" ~ 0,
                                 .default = NA),
      in_london_2011 = case_when(in_census_2011 == 1 & me11_ttwa11cd == "E30000234" ~ 1,
                                 in_census_2011 == 1 & me11_ttwa11cd != "E30000234" ~ 0,
                                 .default = NA)
    ) %>%
    
    # Deprivation vars
    
    # Ethnicity vars - currently, chose to use five ethnic categories - White, Black, Asian, Mixed, Other.
    # If not in any of these categories (e.g. recorded as missing) then set to NA.
    dplyr::mutate(
      ethnicity_1991 = case_when(ethnic9 == 0 ~ "White",
                                 ethnic9 %in% c(1, 2, 70:80) ~ "Black",
                                 between(ethnic9, 3, 6) ~ "Asian",
                                 between(ethnic9, 94, 97) ~ "Mixed",
                                 between(ethnic9, 81, 93) ~ "Other",
                                 .default = NA),
      ethnicity_2001 = case_when(between(ethp0, 101, 199) ~ "White",
                                 between(ethp0, 401, 499) ~ "Black",
                                 between(ethp0, 301, 399) ~ "Asian",
                                 between(ethp0, 201, 299) ~ "Mixed",
                                 between(ethp0, 501, 599) ~ "Other",
                                 .default = NA),
      ethnicity_2011 = case_when(between(ethgrp11, 1, 4) ~ "White",
                                 between(ethgrp11, 14, 16) ~ "Black",
                                 between(ethgrp11, 9, 13) ~ "Asian",
                                 between(ethgrp11, 5, 8) ~ "Mixed",
                                 between(ethgrp11, 17, 18) ~ "Other")
    ) %>%  
    
    # Tenure vars - possible categories are `owner occupier`, `social rent`, 
    # `private rent`, and `other`. Other includes communal establishments
    # and other things that were hard to categorise e.g. `lives rent free`
    dplyr::mutate(
      tenure_1991 = case_when(between(tenure9, 1, 2) ~ "Owner occupier",
                              between(tenure9, 4, 6) ~ "Social rent",
                              between(tenure9, 7, 8) ~ "Private rent",
                              tenure9 %in% c(3, -9) ~ "Other",
                              .default = NA),
      tenure_2001 = case_when(between(tenh0, 0, 2) ~ "Owner occupier",
                              between(tenh0, 3, 4) ~ "Social rent",
                              between(tenh0, 5, 7) ~ "Private rent",
                              tenh0 %in% c(-5, 8, 9) ~ "Other",
                              .default = NA),
      tenure_2011 = case_when(between(tenh11, 0, 2) ~ "Owner occupier",
                              between(tenh11, 3, 4) ~ "Social rent",
                              between(tenh11, 5, 8) ~ "Private rent",
                              tenh11 %in% 9 ~ "Other",
                              .default = NA)
    ) %>%
  
    # Long term illness vars - set to 1 if have LT illness, 0 otherwise. 2011 Census
    # additionally breaks down into LT illnesses which limit daily activities a lot or a little bit,
    # at present we group these into the long-term illness category
    dplyr::mutate(
      long_term_illness_1991 = case_when(ltill9 == 1 ~ 1,
                                         ltill9 == 2 ~ 0,
                                         .default = NA),
      long_term_illness_2001 = case_when(illp0 == 1 ~ 1,
                                         illp0 == 2 ~ 0,
                                         .default = NA),
      long_term_illness_2011 = case_when(between(illp11, 1, 2) ~ 1,
                                         illp11 == 3 ~ 0,
                                         .default = NA)
    ) %>%
  
    # Access to car vars - at present, set to binary indicator for car access
    dplyr::mutate(
      car_access_1991 = case_when(between(cars9, 1, 3) ~ 1,
                                  cars9 == 0 ~ 0,
                                  .default = NA),
      car_access_2001 = case_when(between(cavh0, 1, 10) ~ 1,
                                  cavh0 == 0 ~ 0,
                                  .default = NA),
      car_access_2011 = case_when(between(cavh11, 1, 20) ~ 1,
                                  cavh11 == 0 ~ 0,
                                  .default = NA)
    ) %>%
  
    # Economic activity vars - categorised into employed (FT), employed (PT), self-employed,
    # other economically active (includes waiting to start job + unemployed), student,
    # and economically inactive (includes retired, long term ill, looking after home, etc
    # Based on coding for 2001/2011, automatically set to inactive if aged <16 or >=75
    dplyr::mutate(
      econ_activity_1991 = case_when(alwprim9 == 1 ~ "Employed - Full time",
                                     alwprim9 == 2 ~ "Employed - Part time",
                                     between(alwprim9, 3, 4) ~ "Self employed",
                                     between(alwprim9, 5, 7) ~ "Other active",
                                     alwprim9 == 8 ~ "Student",
                                     between(alwprim9, 9, 12) | age9 < 16 | age9 > 74 ~ "Inactive",
                                     .default = NA),
      econ_activity_2001 = case_when(ecop0 == 2 ~ "Employed - Full time",
                                     ecop0 == 1 ~ "Employed - Part time",
                                     between(ecop0, 3, 6) ~ "Self employed",
                                     between(ecop0, 7, 8) ~ "Other active",
                                     between(ecop0, 9, 16) ~ "Student",
                                     between(ecop0, 17, 21) | agep0 < 16 | agep0 > 74 ~ "Inactive",
                                     .default = NA),
      econ_activity_2011 = case_when(ecop11 == 2 ~ "Employed - Full time",
                                     ecop11 == 1 ~ "Employed - Part time",
                                     between(ecop11, 3, 6) ~ "Self employed",
                                     ecop11 == 7 ~ "Other active",
                                     between(ecop11, 8, 14) ~ "Student",
                                     between(ecop11, 15, 19) | agep11 < 16 | agep11 > 74 ~ "Inactive",
                                     .default = NA)
    ) %>%
    
    # Distance to work vars - 1991 Census records distance to work in bands.
    # 2001 and 2011 Censuses record in 0.1km units. (Note, the metadata is not
    # informative about what the `dtwp0` variable actually measures, so I have assumed
    # it measures distance to work in 0.1km units, the same as for the 2011 dtwp11 variable)
    # We convert the 2011 and 2011 variables into the same bands as the 1991 variable
    
    # First, clean dtwp0 and dtwp11 variables to convert to numeric, 1km units
    # If dtwp0 == "-9", set to NA (signifies no code required)
    # If dtwp11 == "-6" or "-9" set to NA (missing/no code required)
    dplyr::mutate(
      dtwp0 = if_else(dtwp0 == "-9", NA_real_, as.numeric(dtwp0) / 10),
      dtwp11 = if_else(dtwp11 %in% c("-6", "-9"), NA_real_, dtwp11 / 10)
    ) %>%
    
    # Then create banded distance to work variables
    dplyr::mutate(
      distance_to_work_1991 = case_when(wpdtowp9 %in% 1:2 ~ "0-4km",
                                        wpdtowp9 == 3 ~ "5-9km",
                                        wpdtowp9 == 4 ~ "10-19km", 
                                        wpdtowp9 == 5 ~ "20-29km",
                                        wpdtowp9 %in% 6:7 ~ ">30km",
                                        wpdtowp9 == 8 ~ "Home",
                                        wpdtowp9 %in% 9:11 ~ "Other",
                                        econ_activity_1991 == "Inactive" ~ "None",
                                        .default = NA
      ),
      distance_to_work_2001 = case_when(between(dtwp0, 0, 4.9) ~ "0-4km",
                                        between(dtwp0, 5, 9.9) ~ "5-9km",
                                        between(dtwp0, 10, 19.9) ~ "10-19km",
                                        between(dtwp0, 20, 29.9) ~ "20-29km",
                                        dtwp0 >= 30 ~ ">30km",
                                        mtwp0 == 1 & dtwp0 <= 0 ~ "Home", # If transport mode = "home" and distance to work <= 0, set to "home"
                                        mtwp0 != 1 & dtwp0 <= 0 ~ "Other", # If transport mode != "home" and distance to work <= 0, set to "Other" (includes e.g. unemployed and students)
                                        econ_activity_2001 == "Inactive" ~ "None",
                                        .default = NA
      ),
      distance_to_work_2011 = case_when(between(dtwp11, 0, 4.9) ~ "0-4km",
                                        between(dtwp11, 5, 9.9) ~ "5-9km",
                                        between(dtwp11, 10, 19.9) ~ "10-19km",
                                        between(dtwp11, 20, 29.9) ~ "20-29km",
                                        dtwp11 >= 30 ~ ">30km",
                                        mtwp11 == 1 & dtwp11 <= 0 ~ "Home", # If transport mode = "home" and distance to work <= 0, set to "home"
                                        mtwp11 != 1 & dtwp11 <= 0 ~ "Other",
                                        econ_activity_2011 == "Inactive" ~ "None",
                                        .default = NA
      )
    ) %>%
  
    # Occupation vars - we categorise into the nine Standard Occupation Classification Major Groups.
    # The occ909 variable (1991 occupation was unlabelled and in a different format, so have converted
    # to standardised form using the LS metadata)
    dplyr::mutate(
      occupation_major_group_1991 = case_when(between(occ909, 1, 64) ~ "Managers, directors, senior officials",
                                              between(occ909, 65, 117) ~ "Professional",
                                              between(occ909, 118, 172) ~ "Associate professional/technical",
                                              between(occ909, 173, 193) ~ "Administrative/secretarial",
                                              between(occ909, 194, 297) ~ "Skilled trades",
                                              between(occ909, 298, 332) ~ "Caring, leisure, and other services",
                                              between(occ909, 333, 351) ~ "Sales and customer service",
                                              between(occ909, 352, 433) ~ "Process, plant, and machine operatives",
                                              between(occ909, 434, 476) ~ "Elementary",
                                              .default = NA),
      occupation_major_group_2001 = case_when(str_sub(occp0, 1, 1) == "1" ~ "Managers, directors, senior officials",
                                              str_sub(occp0, 1, 1) == "2" ~ "Professional",
                                              str_sub(occp0, 1, 1) == "3" ~ "Associate professional/technical",
                                              str_sub(occp0, 1, 1) == "4" ~ "Administrative/secretarial",
                                              str_sub(occp0, 1, 1) == "5" ~ "Skilled trades",
                                              str_sub(occp0, 1, 1) == "6" ~ "Caring, leisure, and other services",
                                              str_sub(occp0, 1, 1) == "7" ~ "Sales and customer service",
                                              str_sub(occp0, 1, 1) == "8" ~ "Process, plant, and machine operatives",
                                              str_sub(occp0, 1, 1) == "9" ~ "Elementary",
                                              .default = NA),
      occupation_major_group_2011 = case_when(str_sub(occp11, 1, 1) == "1" ~ "Managers, directors, senior officials",
                                              str_sub(occp11, 1, 1) == "2" ~ "Professional",
                                              str_sub(occp11, 1, 1) == "3" ~ "Associate professional/technical",
                                              str_sub(occp11, 1, 1) == "4" ~ "Administrative/secretarial",
                                              str_sub(occp11, 1, 1) == "5" ~ "Skilled trades",
                                              str_sub(occp11, 1, 1) == "6" ~ "Caring, leisure, and other services",
                                              str_sub(occp11, 1, 1) == "7" ~ "Sales and customer service",
                                              str_sub(occp11, 1, 1) == "8" ~ "Process, plant, and machine operatives",
                                              str_sub(occp11, 1, 1) == "9" ~ "Elementary",
                                              .default = NA)
    ) %>%
  
    # Transport mode
    dplyr::mutate(
      transit_1991 = case_when(
        transpo9 %in% 1 ~ "Train",
        transpo9 %in% 2 ~ "Underground",
        transpo9 %in% 3 ~ "Bus",
        transpo9 %in% 4:6 ~ "Private motorised",
        transpo9 %in% 7 ~ "Cycle",
        transpo9 %in% 8 ~ "Pedestrian",
        transpo9 %in% 9 ~ "Other",
        transpo9 %in% 0 ~ "Home",
        econ_activity_1991 == "Inactive" ~ "None",
        .default = NA
      ),
      
      transit_2001 = case_when(
        mtwp0 %in% 1 ~ "Home",
        mtwp0 %in% 2 ~ "Underground", # 2001 categories put tube/metro, light rail, and tram together
        mtwp0 %in% 3 ~ "Train",
        mtwp0 %in% 4 ~ "Bus",
        mtwp0 %in% 5:7 ~ "Private motorised",
        mtwp0 %in% 9 ~ "Cycle",
        mtwp0 %in% 10 ~ "Pedestrian",
        mtwp0 %in% c(8, 11) ~ "Other", # include taxi in other category
        econ_activity_2001 == "Inactive" ~ "None",
        .default = NA
      ),
      
      transit_2011 = case_when(
        mtwp11 %in% 1 ~ "Home",
        mtwp11 %in% 2 ~ "Underground", # 2011 categories put tube/metro, light rail, and tram together
        mtwp11 %in% 3 ~ "Train",
        mtwp11 %in% 4 ~ "Bus",
        mtwp11 %in% 6:8 ~ "Private motorised",
        mtwp11 %in% 9 ~ "Cycle",
        mtwp11 %in% 10 ~ "Pedestrian",
        mtwp11 %in% c(5, 11) ~ "Other", # include taxi in other
        econ_activity_2011 == "Inactive" ~ "None",
        .default = NA
        )
    ) %>%
    
    # Social class variables - generally follow consistent coding across 1991/2001/2011,
    # except set missing/inadequately described/not stated to NA
    dplyr::mutate(
      social_class_1991 = case_when(
        sclas9 %in% c(-9, 8, 9) ~ NA_character_, # set missing/inadequately described to NA
        sclas9 == 1 ~ "Professional",
        sclas9 == 2 ~ "Managerial/technical",
        sclas9 == 3 ~ "Skilled - non-manual",
        sclas9 == 4 ~ "Skilled - manual",
        sclas9 == 5 ~ "Partly skilled",
        sclas9 == 6 ~ "Unskilled",
        sclas9 == 7 ~ "Armed forces",
        .default = NA_character_
      ),
      
      social_class_2001 = case_when(
        sclas0 %in% c(-9, 8, -6) ~ NA_character_, # set missing/inadequately described to NA
        sclas0 == 1 ~ "Professional",
        sclas0 == 2 ~ "Managerial/technical",
        sclas0 == 3 ~ "Skilled - non-manual",
        sclas0 == 4 ~ "Skilled - manual",
        sclas0 == 5 ~ "Partly skilled",
        sclas0 == 6 ~ "Unskilled",
        sclas0 == 7 ~ "Armed forces",
        .default = NA_character_
      ),
      
      social_class_2011 = case_when(
        rgsc11 %in% c(-9, -6) ~ NA_character_, # set missing/inadequately described to NA
        rgsc11 == 10 ~ "Professional",
        rgsc11 == 20 ~ "Managerial/technical",
        rgsc11 == 31 ~ "Skilled - non-manual",
        rgsc11 == 32 ~ "Skilled - manual",
        rgsc11 == 40 ~ "Partly skilled",
        rgsc11 == 50 ~ "Unskilled",
        rgsc11 == 60 ~ "Armed forces",
        .default = NA_character_
      )
    ) %>%
    
    # Marital status - categorise to `single`, `married/civil partnership`, `divorced/separated`, `windowed/surviving partner`
    dplyr::mutate(
      marital_status_1991 = case_when(
        marstat9 == 1 ~ "Single",
        marstat9 %in% 3:4 ~ "Married/civil partnership",
        marstat9 == 5 ~ "Divorced/separated",
        marstat9 == 6 ~ "Widowed/surviving partner",
        .default = NA_character_
      ),
      
      marital_status_2001 = case_when(
        mstp0 == 1 ~ "Single",
        mstp0 %in% 2:3 ~ "Married/civil partnership",
        mstp0 %in% 4:5 ~ "Divorced/separated",
        mstp0 == 6 ~ "Widowed/surviving partner",
        .default = NA_character_
      ),
      
      marital_status_2011 = case_when(
        mstp11 == 1 ~ "Single",
        mstp11 %in% c(2, 6) ~ "Married/civil partnership",
        mstp11 %in% c(3, 4, 7, 8) ~ "Divorced/separated",
        mstp11 %in% c(5, 9) ~ "Widowed/surviving partner",
        .default = NA_character_
      )
    ) %>%
    
    # LAD variables
    dplyr::mutate(
      ctyuaea9 = sprintf("%02d", ctyuaea9 + 1),
      lad_1991 = paste0(ctyuaea9, cyduaea9),
      lad_2001 = me01_lad91cdc,
      lad_2011 = me11_lad91cdc
    ) %>%
    
    # Other variables - binary indicator for sex, ...
    dplyr::mutate(
      sex_1991 = if_else(sex == 1, "Male", "Female"),
      sex_2001 = if_else(sex == 1, "Male", "Female"),
      sex_2011 = if_else(sex == 1, "Male", "Female")
    )
    
    # Generate dataset with year of first plausible cancer to merge to main data 
    
    data_first_plausible_cancer <- data_cleaned %>%
      dplyr::filter(plausible_cancer == 1) %>%
      dplyr::summarise(year_of_first_plausible_cancer = min(year_of_cancer, na.rm = TRUE),
                .by = coreno)
    
    # Join year of first cancer data back to main data (drop ancilliary 'plausible_cancer' variable)
    data_cleaned <- data_cleaned %>% 
      dplyr::left_join(data_first_plausible_cancer,
                by = "coreno") %>%
      dplyr::select(!plausible_cancer)
  
  # Final cleaning -------------------------------------------------------------
  
  # Select relevant columns for final data - retain all mutated columns + individual ID 
  # Take distinct rows only (remove duplicated entries)
  data_final <- data_cleaned %>%
      
    dplyr::select(coreno,
           year_of_birth, 
           year_of_death, 
           age_at_death, 
           year_of_first_cancer,
           dead_at_censor:sex_2011,
           year_of_first_plausible_cancer) %>% 
    
    # Re-order categorical variables and set to factors
    dplyr::mutate(
      across(
        starts_with("ethnicity"),
        ~ factor(., levels = c("White", 
                                "Asian", 
                                "Black", 
                                "Mixed", 
                                "Other"))
        ),
      across(
        starts_with("tenure"),
        ~ factor(., levels = c("Owner occupier", 
                                "Private rent", 
                                "Social rent", 
                                "Other"))
        ),
      across(
        starts_with("distance_to_work"),
        ~ factor(., levels = c("0-4km", 
                                "5-9km", 
                                "10-19km", 
                                "20-29km",
                                ">30km",
                               "Home",
                               "Other",
                               "None"))
      ),
      across(
        starts_with("econ_activity"),
        ~ factor(., levels = c("Employed - Full time", 
                                "Employed - Part time", 
                                "Self employed", 
                                "Student",
                                "Other active",
                                "Inactive"))
      ),
      across(
        starts_with("transit"),
        ~ factor(., levels = c("Private motorised",
                               "Bus",
                               "Pedestrian",
                               "Train",
                               "Underground",
                               "Cycle", 
                               "Home",
                               "Other",
                               "None"))
      ),
      across(
        starts_with("social_class"),
        ~ factor(., levels = c("Professional",
                               "Managerial/technical",
                               "Skilled - non-manual",
                               "Skilled - manual",
                               "Partly skilled",
                               "Unskilled",
                               "Armed forces"))
      ),
      
      across(
        starts_with("marital_status"),
        ~ factor(., levels = c("Single",
                               "Married/civil partnership",
                               "Divorced/separated",
                               "Widowed/surviving partner"))
      )
    ) %>%
    
    # Set character to factor for other vars
    dplyr::mutate(across(where(is.character), as.factor)) %>%
    
    # Set car_access and long_term_illness vars to factor
    dplyr::mutate(across(starts_with(c("car_access", "long_term_illness")), as.factor)) %>%
        
    # Keep distinct rows
    distinct()
    
    return(data_final)
}