### Name: estimate_inverse_probability_weights
### Description: Script to estimate optimal inverse probability weights given a
### class of model using the 'caret' package with train-test split and cross validation
### Author: CK
### Date created: 18-07-2025
### Date last modified: 21-07-2025

# Comments ---------------------------------------------------------------------



# Function ---------------------------------------------------------------------

# @ param 'data' - a dataframe with a binary outcome (must be a factor variable with levels 0/1)
# @ param 'id_var' - Subject ID var
# @ param 'exposure_var' - quoted string specifying the exposure variable to predict
# @ param 'predictors' - vector of quoted strings specifying the predictions to dplyr::select
# @ param 'n_folds' - number of folds for cross-validation (default = 5)
# @ param 'stabilise_ipw' - logical statement to estimate stabilised or unstabilised IPW (default = FALSE)
# @ return 'data_ipw' - original dataframe augmented with IP weights and class (exposure) probabilities

estimate_inverse_probability_weights <- function(data,
                                                 id_var,
                                                 exposure_var,
                                                 predictors,
                                                 n_folds = 5,
                                                 stabilise_ipw = FALSE,
                                                 ...){
  
  # Set up data to pass to model. While 'exposure_var'
  # can be unquoted 'predictors' must be quoted
  data_for_model <- data %>% 
    dplyr::select(exposure_var, id_var,
           all_of(predictors)) %>%
    
    # Rename exposure var to 'A'
    dplyr::rename(A = all_of(exposure_var)) %>%
    
    # dplyr::select columns with more than one factor level to avoid contrasts error when passed to caret::train function
    dplyr::select(where(~ n_distinct(.) > 1)) %>%
  
  # Create folds for cross fitting
  dplyr::mutate(fold = sample(rep_len(seq_len(n_folds), n())))
  
  # Create model matrix of covariates for nuisance estimators
  X <- model.matrix(~ . - 1, data = data_for_model[, predictors, drop = FALSE])
  
  # Cross fit propensity score
  cf <- map(seq_len(n_folds), function(f) {
    train_idx <- which(data_for_model$fold != f)
    test_idx <- which(data_for_model$fold == f)
    train <- data_for_model[train_idx,]
    test <- data_for_model[test_idx,]
    
    # Fit propensity score model
    ps_fit <- cv.glmnet(x = X[train_idx, ],
                        y = data_for_model$A[train_idx],
                        family = "binomial")

    ps <- tibble(
      !!sym(id_var) := test[[id_var]],
      pi1 = predict(ps_fit, newx = X[test_idx,], s = "lambda.min", type = "response")[,1],
      pi0 = 1 - pi1
    )

  })
  
  # Extract all propensity scores
  ps_all <- bind_rows(cf)
  
  # Left join propensity score to main data
  data <- data %>%
    
    left_join(ps_all, by = id_var)
  
  # If 'stabilise_ipw' == TRUE, estimate marginal assignment probability
  # and generate stabilised weights with marginal probability as numerator 
  # and conditional probability as denominator. Else estimate unstabilised
  # weights using only the conditional probability in the denominator
  if(stabilise_ipw == TRUE){
    
    marginal_probability <- sum(data[[exposure_var]] == 1) / nrow(data)
    
    data <- data %>%
      
      mutate(ipw = if_else(.data[[exposure_var]] == 1, 
                           marginal_probability / pi1, 
                           (1 - marginal_probability) / (1 - pi1)))
    
  } else if(stabilise_ipw == FALSE){
    
    data <- data %>%
      
      mutate(ipw = if_else(.data[[exposure_var]] == 1, 
                           1 / pi1, 
                           1 / (1 - pi1)))
    
  }
  
  # Return final dataframe
  return(data)
  
}