### Name: bootstrap_statistic_parallel
### Description: *** update
### Author: CK
### Date created: 18-07-2025
### Date last modified: 21-07-2025

# Comments ---------------------------------------------------------------------

# Function will return observed value of statistic, the R replicated bootstrap
# versions of the same statistic, and the 95% confidence interval for that
# statistic

# Function ---------------------------------------------------------------------

# @ param 'data' - the dataframe to pass to 'boot'
# @ param 'statistic' - the statistic to bootstrap
# @ param 'R' - the number of bootstrap replications
# @ param 'conf_int_type' - the method to use to calculate the bootstrap confidence
# intervals (must be one of "normal", "basic", "student", "percent", or "bca"). Default = "bca"
# @ param 'varlist_for_cluster' - list of variables to export to the cluster
# @ param '...' - extra arguments to pass to boot/boot.ci

bootstrap_statistic_parallel <- function(data,
                                         statistic,
                                         R,
                                         conf_int_type = "bca",
                                         varlist_for_cluster,
                                         ...){
  
  # Get number of cores to use for parallel processing
  n_cores <- detectCores() - 1
  
  # Set up parallel cluster
  cl <- makeCluster(n_cores)
  clusterExport(cl, varlist = varlist_for_cluster)
  clusterEvalQ(cl, {library(dplyr); library(rlang); library(tidyr); library(forcats); library(caret); library(foreach)})
  
  print(paste("Starting bootstrap at", Sys.time()))
  
  # Perform bootstrap replications of specified statistic
  boot_out <- boot(data = data,
                   statistic = statistic,
                   R = R,
                   parallel = "snow",
                   ncpus = n_cores,
                   cl = cl,
                   ...)
  
  print(paste("Starting bootstrap conf int at", Sys.time()))
  
  # Get bootstrap 95% confidence interval using desired method
  boot_ci <- boot.ci(boot_out,
                     type = conf_int_type,
                     parallel = "snow",
                     ncpus = n_cores,
                     cl = cl,
                     ...)
  
  print(paste("Finished bootstrap conf int at", Sys.time()))
  
  # Extract relevant data
  point_estimate <- boot_out$t0
  bootstrap_replications <- boot_out$t
  lower_ci_lim <- boot_ci[[4]][[length(boot_ci[[4]]) - 1]] # Lower CI is second-last element in fourth item of list returned by boot.ci - see ?boot.ci
  upper_ci_lim <- boot_ci[[4]][[length(boot_ci[[4]])]] # Upper CI is last element in fourth item of list returned by boot.ci - see ?boot.ci
  
  # Stop cluster
  stopCluster(cl)
  
  return(list("point_estimate" = point_estimate,
              "bootstrap_replications" = bootstrap_replications,
              "lower_ci_lim" = lower_ci_lim,
              "upper_ci_lim" = upper_ci_lim))
  
}