### Function to generate survival curves using IPTW / IPCW (default is to use GLM to estimate both sets of weights)
### Also have option to compute unweighted survival curves by choosing 'weighted = FALSE'

get_survival_curve_ipw <- function(data,
                                   id_var,
                                   outcome_var,
                                   cens_var,
                                   trt_var,
                                   covars,
                                   weighted = TRUE) {
  
  covar_str <- paste(covars, collapse = " + ")
  trt <- trt_var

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

if(weighted){
  
  ps_formula <- as.formula(
    paste(trt, "~", covar_str)
  )
  
  ps_fit <- glm(ps_formula, family = "binomial", data = data)
  ps_hat <- predict(ps_fit, newdata = data, type = "response")
  p1 <- mean(data[[trt]], na.rm = TRUE)
  
  iptw_df <- tibble(
    !!id_var := data[[id_var]],
    iptw = ifelse(data[[trt]] == 1, 
                  p1 / ps_hat, (1 - p1) / (1 - ps_hat))
  )

long <- dplyr::left_join(long, iptw_df, by = id_var)

cens_den_formula <- as.formula(paste("uncens ~ factor(t) +", trt, "+", covar_str))
cens_num_formula <- as.formula(paste("uncens ~ factor(t)"))

cens_mod_den <- glm(cens_den_formula,
                family = "binomial",
                data = long)

cens_mod_num <- glm(cens_num_formula,
                    family = "binomial",
                    data = long)

long <- long %>% dplyr::mutate(
  pred_uncens_den = predict(cens_mod_den, newdata = ., type = "response"),
  pred_uncens_num = predict(cens_mod_num, newdata = ., type = "response")) %>%
  dplyr::group_by(!!sym(id_var)) %>%
  arrange(t, .by_group = TRUE) %>%
  dplyr::mutate(ipcw = dplyr::lag(cumprod(pred_uncens_num), default = 1) / dplyr::lag(cumprod(pred_uncens_den), default = 1)) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(w = iptw * ipcw)

} else {
  long <- long %>% dplyr::mutate(w = 1)
}

curves_observed <- long %>%
  dplyr::mutate(w_obs = if(weighted) ipcw else 1) %>%
  dplyr::summarise(hazard = sum(w_obs * event) / sum(w_obs), .by = t) %>%
  arrange(t) %>%
  dplyr::mutate(surv = cumprod(1 - hazard), mtp_id = 1)

curves_switch <- long %>%
  dplyr::filter(.data[[trt]] == 0) %>%
  dplyr::summarise(hazard = swum(w * event) / sum(w), .by = t) %>%
  arrange(t) %>%
  dplyr::mutate(surv = cumprod(1 - hazard), mtp_id = 2)

curves <- dplyr::bind_rows(curves_observed, curves_switch)

return(curves)

}
