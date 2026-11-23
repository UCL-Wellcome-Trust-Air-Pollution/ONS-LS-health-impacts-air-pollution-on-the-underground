### Function to generate survival curves using g-formula (default is to use GLM to estimate hazard function)

get_survival_curve_g_formula <- function(data,
                                         id_var,
                                         outcome_var,
                                         cens_var,
                                         trt_var,
                                         covars){
  
  covar_str <- paste(covars, collapse = " + ")
  trt <- trt_var
  
  # Reshape data to person-time long format
  long <- data %>%
    pivot_longer(
      cols = c(
        matches(paste0("^", outcome_var, "_\\d+$")),
        matches(paste0("^", cens_var, "_\\d+$"))
      ),
      names_to = c(".value", "t"),
      names_pattern = paste0("^(", outcome_var, "|", cens_var, ")_(\\d+)$")
    ) %>%
    dplyr::rename(event = !!outcome_var,
                  uncens = !!cens_var) %>%
    dplyr::mutate(t = as.integer(t)) %>%
    dplyr::group_by(!!sym(id_var)) %>%
    arrange(t, .by_group = TRUE) %>%
    dplyr::mutate(event = pmax(event - dplyr::lag(event, default = 0L), 0L)) %>%
    dplyr::mutate(
      event = coalesce(event, 0L),
      uncens = coalesce(uncens, 1L),
      cens = 1L - uncens,
      prior_exit = dplyr::lag(cumsum(event + cens), default = 0L) > 0L
    ) %>%
    dplyr::filter(!prior_exit) %>%
    dplyr::select(-prior_exit) %>% 
    dplyr::ungroup()
  
  # Extract number of time periods from main data
  K <- data %>%
    dplyr::select(matches(paste0("^", outcome_var, "_\\d+$"))) %>%
    names() %>%
    str_extract("\\d+$") %>%
    as.integer() %>%
    max()
  
  # Fit pooled logistic model for conditional hazard
  trt_time <- paste0("factor(t) * ", trt)
  haz_formula <- as.formula(paste("event ~", trt_time, "+", covar_str))
  haz_fit <- glm(haz_formula, family = binomial, data = long)
  
  # Get predictions on full (uncensored) grid
  grid <- data %>%
    dplyr::select(all_of(c(id_var, trt, covars))) %>%
    dplyr::mutate(.subject = row_number()) %>%
    expand_grid(t = seq_len(K)) 
  
  curves <- dplyr::bind_rows(
    grid %>% dplyr::mutate(mtp_id = 1),
    grid %>% dplyr::mutate(!!trt := 0, mtp_id = 2)
  ) %>% 
    dplyr::mutate(h = predict(haz_fit, newdata = ., type = "response")) %>%
    dplyr::group_by(.subject, mtp_id) %>%
    arrange(t, .by_group = TRUE) %>%
    dplyr::mutate(surv_i = cumprod(1 - h)) %>%
    dplyr::ungroup() %>%
    dplyr::summarise(
      hazard = mean(h),
      surv = mean(surv_i),
      .by = c(mtp_id, t)
    )
  
  return(curves)
}