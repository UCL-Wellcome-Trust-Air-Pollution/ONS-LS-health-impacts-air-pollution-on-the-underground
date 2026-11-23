### Name: make_data_underground_train_multi_wave_ipw
### Description: Script to generate cohort of underground and train users across
### multiple Census waves, with IP weights iteratively updated at each Census wave
### among eligible sample (e.g. sample who did not drop out of the Census, moved out 
### of London, stopped commuting to work, or stopped commuting via tube or train)
### Author: CK
### Date created: 13-08-2025
### Date last modified: 13-08-2025

# Comments ---------------------------------------------------------------------

# Function ---------------------------------------------------------------------

# @ param `data` - input dataframe
# @ param `predictors` - predictors to estimate IPW
# @ param `method` - method to estimate IPW 
# @ param `parallelise` - logical for whether to parallelise estimation of IPW
# @ param `...` - other args
# @ return `data_underground_train_commuters` - dataframe of underground/train commuters with multi-wave IPW appended

make_data_underground_train_multi_wave_ipw <- function(data,
                                                       predictors,
                                                       method,
                                                       parallelise = FALSE,
                                                       ...){
  
  # Generate fresh ID variable (as-if bootstrap rows were all different observations)
  data <- data %>% 
    
    dplyr::mutate(id = row_number())
  
  # Estimate IPW for cohort of 1991 tube or train commuters
  data_underground_train_commuters_1991 <- data %>%
    
    # dplyr::select relevant features
    dplyr::select(id, transit_1991, paste0(predictors, "_1991")) %>%
    
    # Generate treatment indicator
    dplyr::mutate(underground = factor(if_else(transit_1991 == "Underground", 1, 0))) %>%
    
    # Get rid of unused factors
    dplyr::mutate(across(where(is.factor), fct_drop)) %>%
    
    # Estimate inverse probability weights
    estimate_inverse_probability_weights( 
      id_var = "id",
      exposure_var = "underground", 
      predictors = paste0(predictors, "_1991"), 
      n_folds = 5, 
      stabilise_ipw = FALSE,
      ...) %>%
    
    # dplyr::select ID variable and IPW column and dplyr::rename to 'ipw_1991'
    dplyr::select(id, ipw, underground) %>%
    
    dplyr::rename(ipw_1991 = ipw,
           underground_1991 = underground)
  
  # Estimate IPW for 2001 cohort of tube or train commuters
  data_underground_train_commuters_2001 <- data %>%
    
    # dplyr::select subset of tube or train commuters in 1991 and 2001
    dplyr::filter(in_census_2001 == 1,
           transit_2001 %in% c("Underground", "Train")) %>%
    
    # dplyr::filter NA values in covariates (both 1991 and 2001)
    dplyr::filter(if_all(ends_with(c("1991", "2001")), ~ !is.na(.))) %>%
    
    # dplyr::select relevant features
    dplyr::select(id, 
           transit_1991, 
           transit_2001, 
           paste0(predictors, "_1991"),
           paste0(predictors, "_2001")) %>%
    
    # Generate treatment indicator
    dplyr::mutate(underground = factor(if_else(transit_2001 == "Underground", 1, 0))) %>%
    
    # Get rid of unused factors
    dplyr::mutate(across(where(is.factor), fct_drop)) %>%
    
    # Estimate inverse probability weights
    estimate_inverse_probability_weights( 
      id_var = "id",
      exposure_var = "underground", 
      predictors = c(paste0(predictors, "_1991"),
                     paste0(predictors, "_2001"),
                     "transit_1991"), 
      n_folds = 5, 
      stabilise_ipw = FALSE,
      ...) %>%
    
    # Estimate numerator for stabilised IPW non-parametrically (treatment probability conditional on past treatment)
    dplyr::mutate(ipw_numerator = sum(underground == 1, na.rm = TRUE) / n(), .by = transit_1991) %>% 
    
    # dplyr::select ID variable and IPW column
    dplyr::select(id, ipw, ipw_numerator, underground) %>%
    
    dplyr::rename(ipw_2001 = ipw,
           ipw_numerator_2001 = ipw_numerator,
           underground_2001 = underground) %>%

    # Stabilise IP weights
    dplyr::mutate(ipw_2001 = if_else(underground_2001 == 1,
                              ipw_numerator_2001 * ipw_2001,
                              (1 - ipw_numerator_2001) * ipw_2001))
  
  # Estimate IPW for 2011 cohort of tube or train commuters
  data_underground_train_commuters_2011 <- data %>%
    
    # dplyr::select subset of tube or train commuters in 2011
    dplyr::filter(in_census_2001 == 1,
           in_census_2011 == 1,
           transit_2001 %in% c("Underground", "Train"),
           transit_2011 %in% c("Underground", "Train")) %>%
    
    # dplyr::filter NA values in covariates (1991, 2001, and 2011)
    dplyr::filter(if_all(ends_with(c("1991", "2001", "2011")), ~ !is.na(.))) %>%
    
    # dplyr::select relevant features
    dplyr::select(id, 
           transit_1991, 
           transit_2001,
           transit_2011,
           paste0(predictors, "_1991"),
           paste0(predictors, "_2001"),
           paste0(predictors, "_2011")) %>%
    
    # Generate treatment indicator
    dplyr::mutate(underground = factor(if_else(transit_2011 == "Underground", 1, 0))) %>%
    
    # Get rid of unused factors
    dplyr::mutate(across(where(is.factor), fct_drop)) %>%
    
    # Estimate inverse probability weights
    estimate_inverse_probability_weights(
      id_var = "id",
      exposure_var = "underground", 
      predictors = c(paste0(predictors, "_1991"),
                     paste0(predictors, "_2001"),
                     paste0(predictors, "_2011"),
                     "transit_1991",
                     "transit_2001"),
      n_folds = 5,
      stabilise_ipw = FALSE,
      ...) %>%
    
    # Estimate numerator for stabilised IPW non-parametrically (treatment probability conditional on past treatment)
    dplyr::mutate(ipw_numerator = sum(underground == 1, na.rm = TRUE) / n(), .by = c(transit_1991, transit_2001)) %>%
    
    # dplyr::select ID variable and IPW column and dplyr::rename to 'ipw_1991'
    dplyr::select(id, ipw, ipw_numerator, underground) %>%
    
    dplyr::rename(ipw_2011 = ipw,
           ipw_numerator_2011 = ipw_numerator,
           underground_2011 = underground) %>%
    
    # Stabilise IP weights
    dplyr::mutate(ipw_2011 = if_else(underground_2011 == 1,
                              ipw_numerator_2011 * ipw_2011,
                              (1 - ipw_numerator_2011) * ipw_2011))
  
  # Generate final wide data frame with merged IP weights for each Census wave
  data_underground_train_commuters <- data %>%
    
    dplyr::left_join(data_underground_train_commuters_1991, by = "id") %>%
    dplyr::left_join(data_underground_train_commuters_2001, by = "id") %>%
    dplyr::left_join(data_underground_train_commuters_2011, by = "id")
  
  return(data_underground_train_commuters)
}