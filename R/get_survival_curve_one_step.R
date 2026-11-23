### Name: get_survival_curve_one_step
### Description: Function to estimate survival curve using one-step AIPW estimator
### (IPW + g-formula) with both nuisance functions estimated using ML techniques
### Author: CK
### Date created: 03-06-2025
### Date last modified: 03-06-2025

# Comments ---------------------------------------------------------------------

# Currently, use glmnet (regularised regression) to estimate IPW (seems to balance well)
# and use random forest for conditional survival probability
# We censor data points where the number of events (in both treat/control groups) is fewer than
# 'censor_count_threshold' (default is 10). This is because we use information from both treated/untreated groups
# to construct the survival curves at each time point in each treatment arm

# Function ---------------------------------------------------------------------

# @ param 'data' - dataframe to pass to function
# @ param 'ps_covariates' - vector of quoted covariate names to pass to propensity score model
# @ param 'outcome_covariates' - vector of quoted covariate names to pass to outcome model
# @ param 'trt' - quoted name of treatment variable
# @ param 'time' - quoted name of time variable
# @ param 'event' - quoted name of event indicator
# @ param 'id' - quoted name of ID column (default is NULL in which case function creates ID column equal to row number)
# @ param 'folds' - number of folds to use for cross fitting (default = 5)
# @ param 'eps' - epsilon level to truncate extreme propensity scores (default = 0.01)
# @ param 'level' - confidence level for the pointwise confidence intervals (default is 0.95)
# @ param 'n_years_to_aggregate' - n years to aggregate survival curves to (default = 1, no aggregation)
# @ param 'censor_count_threshold' - threshold to censor counts (for disclosure, default = 10 as per ONS guidance)

get_survival_curve_one_step <- function(data, 
                                        ps_covariates, 
                                        outcome_covariates,
                                        trt, 
                                        time, 
                                        event,
                                        id = NULL,
                                        n_folds = 5,
                                        eps = 0.01,
                                        level = 0.95,
                                        n_years_to_aggregate = 1,
                                        censor_count_threshold = 10) {
  
  # Expects obs_time to be 1-based: earliest possible event time is 1
  # and t = 0 is the pre-study baseline
  
  z<- qnorm(1 - (1 - level) / 2)
  
  # Standardise column names
  df <- data %>% 
    rename(A = all_of(trt), obs_time = all_of(time), obs_event = all_of(event)) %>%
    
    # Drop if time variable is NA (can happen with cancer which occurred before study initiation)
    filter(!is.na(obs_time))
  
  df <- if(is.null(id)) mutate(df, id = row_number()) else rename(df, id = all_of(id))
  
  # Make grid of time periods to evaluate survival curve
  tgrid <- seq_len(max(df$obs_time, na.rm = TRUE))
  
  # Create folds for cross fitting
  df <- df %>% mutate(fold = sample(rep_len(seq_len(n_folds), n())))
  
  # Create model matrix of covariates for nuisance estimators
  X <- model.matrix(~ . - 1, data = df[, ps_covariates, drop = FALSE])
  
  # Cross fit nuisance estimators
  cf <- map(seq_len(n_folds), function(f) {
    train_idx <- which(df$fold != f)
    test_idx <- which(df$fold == f)
    train <- df[train_idx,]
    test <- df[test_idx,]
    
    # Fit propensity score model
    ps_fit <- cv.glmnet(x = X[train_idx, ],
                        y = df$A[train_idx],
                        family = "binomial")
    ps <- tibble(
      id = test$id,
      pi1 = predict(ps_fit, newx = X[test_idx,], s = "lambda.min", type = "response")[,1]
    )
    
    # Fit model for conditional hazard rate at each time
    haz_fit <- ranger(
      reformulate(c("period", "A", outcome_covariates), response = "d"),
      data = expand_person_time(train, tgrid) %>%
        select(period, A, all_of(outcome_covariates), d),
      probability = TRUE
    )
    
    # Get predicted survival probabilities under different treatment assignments
    surv <- reduce(
      map(0:1, ~ predict_survival(haz_fit, test, tgrid, outcome_covariates, .x)),
      left_join, by = c("id", "t")
    )
    list(ps = ps, surv = surv)
  })
  
  # Get estimated propensity scores and survival probabilities across folds
  ps_all <- map_dfr(cf, "ps")
  surv_all <- map_dfr(cf, "surv")
  
  # Create influence function estimates to aggregate
  influence <- expand_grid(id = df$id, t = tgrid) %>%
    left_join(select(df, id, A, obs_time, obs_event), by = "id") %>%
    left_join(ps_all, by = "id") %>%
    left_join(surv_all, by = c("id", "t")) %>%
    mutate(
      pi1 = pmin(pmax(pi1, eps), 1 - eps),
      pi0 = 1 - pi1,
      Y = as.integer(obs_event == 0L | obs_time > t),
      D0 = as.integer(A == 0L) / pi0 * (Y - conditional_survival_prob_0) + conditional_survival_prob_0,
      D1 = as.integer(A == 1L) / pi1 * (Y - conditional_survival_prob_1) + conditional_survival_prob_1,
      D_diff = D1 - D0
    )
  
  # Get reporting periods from n_years_to_aggregate variable
  t_max <- max(tgrid)
  remainder <- t_max %% n_years_to_aggregate
  reporting_periods <- seq(
    remainder + n_years_to_aggregate,
    t_max,
    by = n_years_to_aggregate
  )
  
  # Create anchor point for plotting
  anchor <- tibble(
    arm = c("A=0", "A=1"),
    t = 0,
    estimate = 1,
    se = 0,
    conf_low = 1,
    conf_high = 1
  )
  
  # Get survival curves with pointwise CIs
  survival_curves <- influence %>% 
    pivot_longer(c(D0, D1), names_to = "arm", values_to = "D") %>% 
    mutate(arm = recode(arm, D0 = "A=0", D1 = "A=1")) %>%
    summarise(estimate = mean(D), 
              se = sd(D) / sqrt(n()), 
              n_event = sum(obs_time == t & obs_event == 1), # n events
              .by = c(arm, t)) %>%
    mutate(conf_low = estimate - z * se,
           conf_high = estimate + z * se) %>%
    
    # Aggregate results by reporting period - set by n_years_to_aggregate variable
    mutate(reporting_period = reporting_periods[findInterval(t, c(0, reporting_periods), left.open = TRUE)]) %>%
    mutate(n_event = sum(n_event),
           .by = c(arm, reporting_period)) %>%
    
    # Suppress data points built using fewer than n_event events
    mutate(across(c(estimate, se, conf_low, conf_high), ~ if_else(n_event < censor_count_threshold, NA, .x))) %>%
    
    # Bind to anchor at t = 0
    bind_rows(anchor, .) %>%
    arrange(arm, t) %>%
    filter(t %in% c(0, reporting_periods))
  
  # Get pointwise estimate + CI for difference between survival curves
  diff_anchor <- tibble(t = 0, estimate = 0, se = 0, conf_low = 0, conf_high = 0)
  diff_curve <- influence %>%
    summarise(estimate = mean(D_diff),
              se = sd(D_diff) / sqrt(n()),
              n_event = sum(obs_time == t & obs_event == 1),
              .by = t) %>%
    mutate(conf_low = estimate - z * se,
           conf_high = estimate + z * se) %>%
    mutate(reporting_period = reporting_periods[findInterval(t, c(0, reporting_periods), left.open = TRUE)]) %>%
    mutate(n_event = sum(n_event),
           .by = c(reporting_period)) %>%
    
    # Suppress data points built using fewer than n_event events
    mutate(across(c(estimate, se, conf_low, conf_high), ~ if_else(n_event < censor_count_threshold, NA, .x))) %>%
    
    # Bind to diff_anchor at t = 0
    bind_rows(diff_anchor, .) %>%
    arrange(t) %>%
    filter(t %in% c(0, reporting_periods))
  
  # Return list of outputs
  list(
    influence = influence,
    survival_curves = survival_curves,
    diff_curve = diff_curve,
    diff_final = filter(diff_curve, t == max(t))
  )
  
}