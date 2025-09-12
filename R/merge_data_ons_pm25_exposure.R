### Name: merge_data_ons_pm25_exposure
### Description: Script to merge ONS-LS data with origin-destination PM2.5 
### exposure data for 1991, 2001, and 2011
### Author: CK
### Date created: 14-07-2025
### Date last modified: 14-07-2025

# Comments ---------------------------------------------------------------------

# Function ---------------------------------------------------------------------

# @ param `path_data_pm25_origin_destination_1991_raw` - path to 1991 linked exposure data
# @ param `path_data_pm25_origin_destination_2001_raw` - path to 2001 linked exposure data
# @ param `path_data_pm25_origin_destination_2011_raw` - path to 2011 linked exposure data
# @ param `path_data_pm25_a_bins` - path to binned ambient PM2.5 exposure data
# @ param `path_data_pm25_tfl_bins` - path to binned TfL commute PM2.5 exposure data
# @ param `path_data_time_tfl_bins` - path to binned TfL commute travel time data
# @ param `pm25_a_var` - ambient PM2.5 variable name
# @ param `pm25_tfl_var` - TfL PM2.5 variable name
# @ param `time_tfl_var` - TfL travel time variable name
# @ param `data_ons_ls_cleaned` - main ONS-LS dataframe to merge
# @ return `data_ons_ls_cleaned_pm25` - main ONS-LS data with merged exposure data

merge_data_ons_pm25_exposure <- function(path_data_pm25_origin_destination_1991_raw,
                                         path_data_pm25_origin_destination_2001_raw,
                                         path_data_pm25_origin_destination_2011_raw,
                                         path_data_pm25_a_bins,
                                         path_data_pm25_tfl_bins,
                                         path_data_time_tfl_bins,
                                         pm25_a_var,
                                         pm25_tfl_var,
                                         time_tfl_var,
                                         data_ons_ls_cleaned){
  
  # Load PM2.5 and journey time data to de-code binned data
  data_pm25_a_bins <- read.csv(path_data_pm25_a_bins) %>%
    clean_names()
  
  data_pm25_tfl_bins <- read.csv(path_data_pm25_tfl_bins) %>%
    clean_names() 
  
  data_time_tfl_bins <- read.csv(path_data_time_tfl_bins) %>%
    clean_names()
  
  # Load origin-destination PM2.5 exposure data for 1991/2001/2011 and clean using `clean_data_ons_pm25_exposure` function
  data_pm25_origin_destination_1991_cleaned <- read_dta(path_data_pm25_origin_destination_1991_raw) %>%
    
    clean_data_ons_pm25_exposure(data_pm25_a_bins = data_pm25_a_bins,
                                 pm25_a_var = pm25_a_var,
                                 data_pm25_tfl_bins = data_pm25_tfl_bins,
                                 pm25_tfl_var = pm25_tfl_var,
                                 data_time_tfl_bins = data_time_tfl_bins,
                                 time_tfl_var = time_tfl_var,
                                 year = "1991")
  
  data_pm25_origin_destination_2001_cleaned <- read_dta(path_data_pm25_origin_destination_2001_raw) %>%
    
    clean_data_ons_pm25_exposure(data_pm25_a_bins = data_pm25_a_bins,
                                 pm25_a_var = pm25_a_var,
                                 data_pm25_tfl_bins = data_pm25_tfl_bins,
                                 pm25_tfl_var = pm25_tfl_var,
                                 data_time_tfl_bins = data_time_tfl_bins,
                                 time_tfl_var = time_tfl_var,
                                 year = "2001")
  
  data_pm25_origin_destination_2011_cleaned <- read_dta(path_data_pm25_origin_destination_2011_raw) %>%
    
    clean_data_ons_pm25_exposure(data_pm25_a_bins = data_pm25_a_bins,
                                 pm25_a_var = pm25_a_var,
                                 data_pm25_tfl_bins = data_pm25_tfl_bins,
                                 pm25_tfl_var = pm25_tfl_var,
                                 data_time_tfl_bins = data_time_tfl_bins,
                                 time_tfl_var = time_tfl_var,
                                 year = "2011")
  
  # Merge to main ONS-LS data using left join (retain all records in ONS-LS data)
  data_ons_ls_cleaned_pm25 <- data_ons_ls_cleaned %>%
    
    left_join(data_pm25_origin_destination_1991_cleaned, by = "coreno") %>%
    left_join(data_pm25_origin_destination_2001_cleaned, by = "coreno") %>%
    left_join(data_pm25_origin_destination_2011_cleaned, by = "coreno")
  
  return(data_ons_ls_cleaned_pm25)
  
}