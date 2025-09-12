### Name: estimate_inverse_probability_weights
### Description: Script to estimate optimal inverse probability weights given a
### class of model using the 'caret' package with train-test split and cross validation
### Author: CK
### Date created: 18-07-2025
### Date last modified: 21-07-2025

# Comments ---------------------------------------------------------------------

# This function allows the user to optimise estimation of inverse probability weights using a
# generic prediction method through the 'caret' package. The user can specify a generic 
# prediction method supported by caret::train. In addition, various method-specific arguments
# can be supplied via the '...' argument. See ?train for further details. By default, the
# function uses k-fold cross validation with k = 10, but this can be set manually.
# A test set is held out to derive the final performance metrics. For classification, we
# use the log-loss and the class prediction accuracy. By default, the train-test split
# is set to 80-20, but this can be chosen manually by the user. The function returns 
# the original dataframe with IP weights and class probabilities appended. 
# Parallel processing is supported via the 'parallel' argument (default = TRUE).
# The argument 'stabilise_ipw' allows the user to specify stabilised IPW (defined as P(D) / P(D|X))
# or unstabilised IPW (defined as 1 / P(D|X)).

# Note that the caret::train function requires factor variables with names other than 0/1 for
# certain classification algorithms (e.g. ranger). Therefore I temporarily convert the factor
# levels to "yes" / "no" to pass to the IPW function and then convert back at the end

# Function ---------------------------------------------------------------------

# @ param 'data' - a dataframe with a binary outcome (must be a factor variable with levels 0/1)
# @ param 'exposure_var' - unquoted string specifying the exposure variable to predict
# @ param 'predictors' - vector of quoted strings specifying the predictions to select
# @ param 'method' - the method to pass to caret::train (see package documantation for supported methods)
# @ param 'train_test_split' - numeric variable specifying proportion of data to use for training (default = 0.8)
# @ param 'n_folds' - number of folds for cross-validation (default = 10)
# @ param 'parallelise' - logical statement to require parallel processing (useful for computationally expensive methods)
# @ param 'stabilise_ipw' - logical statement to estimate stabilised or unstabilised IPW (default = TRUE)
# @ return 'data_ipw' - original dataframe augmented with IP weights and class (exposure) probabilities

estimate_inverse_probability_weights <- function(data,
                                                 exposure_var,
                                                 predictors,
                                                 method,
                                                 train_test_split = 0.8,
                                                 n_folds = 10,
                                                 parallelise = FALSE,
                                                 stabilise_ipw = TRUE,
                                                 ...){
  
  # Checks
  
  
  # Clean up parallel processing between runs
  unregister_dopar <- function(){
    env <- foreach:::.foreachGlobals
    rm(list = ls(name = env), pos = env)
  }
  
  unregister_dopar()
  
  # If parallel specified, set up parallel processing
  if(parallelise == TRUE){
    cl <- makePSOCKcluster(detectCores())
    registerDoParallel(cl)
  }
  
  # Set up data to pass to model. While 'exposure_var'
  # can be unquoted 'predictors' must be quoted
  data_for_model <- data %>% 
    select({{exposure_var}},
           all_of(predictors)) %>%
    
    # Select columns with more than one factor level to avoid contrasts error when passed to caret::train function
    select(where(~ n_distinct(.) > 1)) %>%
    
    # mutate factor levels to avoid error with make.names (note outcome variable must be
    # binary 0/1 coded)
    mutate("{{exposure_var}}" := fct_recode({{exposure_var}}, "yes" = "1", "no" = "0"))
  
  # Set trainControl parameters
  train_control <- trainControl(method = "cv",
                                number = n_folds,
                                classProbs = TRUE,
                                summaryFunction = mnLogLoss)
  
  # Generate formula to pass to model - convert outcome variable to factor
  fmla <- formula(paste0(as_string(ensym(exposure_var)), " ~ ", "."))
  
  # Set up tuning grid
  tune_grid <- expand.grid(
    alpha = c(0, 0.5, 1),
    lambda = seq(0.0001, 0.1, length = 10)
  )
  
  # Train model on the training data with hyperparameter optimisation - specify
  # additional arguments using '...' argument. Set preProcess = 'scale' to rescale
  # predictors (advised for penalised regression)
  mod <- train(fmla,
               data = data_for_model,
               trControl = train_control,
               tuneGrid = tune_grid,
               na.action = na.pass,
               method = method,
               preProcess = c("scale"),
               metric = "logLoss",
               ...)
  
  # If parallel specified, close cluster
  if(parallelise == TRUE){
    stopCluster(cl)
  }
  
  # Get final predicted class probabilities on full dataset
  class_probabilities <- predict(mod, data_for_model, type = "prob")$yes
  
  # Extract true class membership
  class_true <- pull(data_for_model, {{exposure_var}})
  
  # If 'stabilise_ipw' == TRUE, estimate marginal assignment probability
  # and generate stabilised weights with marginal probability as numerator 
  # and conditional probability as denominator. Else estimate unstabilised
  # weights using only the conditional probability in the denominator
  if(stabilise_ipw == TRUE){
    
    marginal_probability <- sum(class_true == "yes") / length(class_true)
    
    ipw <- ifelse(class_true == "yes", 
                  marginal_probability / class_probabilities, 
                  (1 - marginal_probability) / (1 - class_probabilities))
    
  } else if(stabilise_ipw == FALSE){
    
    ipw <- ifelse(class_true == "yes", 
                  1 / class_probabilities, 
                  1 / (1 - class_probabilities))
    
  }
  
  # Bind to original data
  data_out <- cbind(data,
                    ipw,
                    class_probabilities)
  
  # Return final dataframe
  return(data_out)
  
}