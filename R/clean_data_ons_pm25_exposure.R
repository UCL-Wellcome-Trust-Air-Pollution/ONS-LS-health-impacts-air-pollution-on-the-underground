### Name: clean_data_ons_pm25_exposure
### Description: Script to clean TFL origin-destination PM2.5 exposure data 
### Author: CK
### Date created: 14-07-2025
### Date last modified: 14-07-2025

# Comments ---------------------------------------------------------------------

# Function which takes as input a dataframe of binned ambient and TfL Pm2.5 exposures
# and TfL journey times, joins the lookup tables to convert the binned exposures
# back to numeric variables, finds the midpoint of each bin range, and generates
# a `cumulative_pm25_tfl` variable which aims to capture the cumulative PM2.5 exposure
# on the tube for each commute observed in the data

# Function ---------------------------------------------------------------------

clean_data_ons_pm25_exposure <- function(data_ons_pm25_exposure,
                                         data_pm25_a_bins,
                                         pm25_a_var,
                                         data_pm25_tfl_bins,
                                         pm25_tfl_var,
                                         data_time_tfl_bins,
                                         time_tfl_var,
                                         year){
  
  # Change columns to numeric and set "NA" to NA
  data_ons_pm25_exposure_cleaned <- data_ons_pm25_exposure %>%
    
    mutate(across(starts_with("qual_"), ~ ifelse(. == "TRUE", 1, 0))) %>%
    
    mutate(across(where(is.character), ~ ifelse(. == "NA", NA_character_, .))) %>%
    
    mutate(across(where(is.character), as.numeric)) %>%
    
    # Left join to ambient PM2.5 bins lookup
    left_join(data_pm25_a_bins, by = pm25_a_var) %>%
    
    # Left join to TfL PM2.5 bins lookup
    left_join(data_pm25_tfl_bins, by = pm25_tfl_var) %>%
    
    # Left join to TfL travel time bins lookup
    left_join(data_time_tfl_bins, by = time_tfl_var) %>%
    
    # Generate variables 1pm25_a_mid`, `pm25_tfl_mid` & `time_tfl_mid` equal to the midpoint
    # of the lower/upper limits on the average TfL PM2.5 exposure and the journey
    # time specified by the bin lookups
    mutate(pm25_a_mid = (pm25_a_b_lower + pm25_a_b_upper) / 2,
           pm25_tfl_mid = (pm25_tfl_b_lower + pm25_tfl_b_upper) / 2,
           time_tfl_mid = (time_tfl_b_lower + time_tfl_b_upper) / 2) %>%
    
    # Generate variable `cumulative_pm25_tfl` equal to the product of `pm25_tfl_mid` &
    # `time_tfl_mid` - aim to capture the cumulative exposure for each journey
    # Express in terms of minutes not seconds for interpretation purposes (hence divide
    # by 60)
    mutate(cumulative_pm25_tfl = pm25_tfl_mid * time_tfl_mid / 60) %>%
    
    # Add year suffix to non-matching variables for merging
    rename_with(~str_c(., "_", year), !coreno)
    
}