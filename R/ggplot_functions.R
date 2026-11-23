### Name: ggplot_functions
### Description: List of functions for making custom ggplots
### Author: CK
### Date created: 09-06-2025
### Date last modified: 09-06-2025

# Comments ---------------------------------------------------------------------

# General utility functions for ggplot (survival curves, etc)

# Functions --------------------------------------------------------------------

# Function to produce heat map/tile plot (useful for comparing transitions between one Census
# wave and another)

make_heat_map_by_census_waves <- function(data,
                                          first_census_wave,
                                          second_census_wave,
                                          plot_var,
                                          in_census_var,
                                          plot_type){
  
  if(!plot_type %in% c("absolute", "proportion")) stop("Please select plot_type `proportion` (for percentage of individuals in each group) or `absolute` (for the absolute number of individuals in each group)")
  
  # Generate variable name to pass to dplyr::filter function
  first_census_wave_var <- englue("{{in_census_var}}_{{first_census_wave}}")
  second_census_wave_var <- englue("{{in_census_var}}_{{second_census_wave}}")
  
  # Generate variable names for plotting
  plot_var_first_census_wave <- englue("{{plot_var}}_{{first_census_wave}}")
  plot_var_second_census_wave <- englue("{{plot_var}}_{{second_census_wave}}")
  
  # dplyr::filter data to retain individuals present in both census waves with non-missing data
  data_dplyr::filtered <- data %>%
    
    dplyr::filter(
      .data[[first_census_wave_var]] == 1 &
        .data[[second_census_wave_var]] == 1 &
        !is.na(.data[[plot_var_first_census_wave]]) &
        !is.na(.data[[plot_var_second_census_wave]])
      )
  
  # Generate summary dataset of counts and proportions by `plot_var` and census wave - plot
  # var is a categorical variable
  data_for_plot <- data_dplyr::filtered %>%
    
    # Absolute values
    dplyr::summarise(
      n = n(),
              .by = c(!!sym(plot_var_first_census_wave),
                      !!sym(plot_var_second_census_wave))
      ) %>%
  
  # Proportions
  dplyr::mutate(
    perc = n / sum(n) * 100,
    .by = !!sym(plot_var_first_census_wave)
  )
  
  # set fill var depending on plot type - if not absolute then must be proportions
  fill_var <- ifelse(plot_type == "absolute", "n", "perc") 
  
  # Make heat map
  heat_map <- data_for_plot %>%
    
    ggplot(aes(x = !!sym(plot_var_second_census_wave),
               y = !!sym(plot_var_first_census_wave))) + 
    
    # Put first census wave on y-axis for legibility
    geom_tile(aes(fill = !!sym(fill_var)),
              colour = "#FFFFFF") + 
        
    geom_text(aes(label = round(!!sym(fill_var), 1),
                  fontface = "bold"),
              colour = "black",
              size = 5) + 
    
    plot_opts +
    
    heat_map_opts
  
  return(heat_map)
  
}

# Function to produce survival curves using `ggsurvplot` function from survminer package

make_plot_survival_curves <- function(data,
                                      time_var,
                                      event_var,
                                      strata_var,
                                      facet_var = NULL,
                                      palette,
                                      x_lab = NULL,
                                      y_lab = NULL){
  
  # Create formula to pass to survfit
  fmla <- formula(paste0("Surv(time = ", englue("{{time_var}}"), " , event = ", englue("{{event_var}}"), ") ~ ", englue("{{strata_var}}")))
  
  # Create survfit object using desired variables/data
  fit <- surv_fit(fmla, data = data)
  
  # If facet_var is NULL, NA or missing, make standard ggsurvplot, else make facet version
  if(missing(facet_var) || is.null(facet_var) || is.na(facet_var)){
  
  # Create ggsurv object using survfit object and data
  ggsurv <- ggsurvplot(fit, data = data, palette = palette, censor = FALSE, legend.labs = levels(data[[englue("{{strata_var}}")]]))
  
  # Extract ggplot 
  plot <- ggsurv[["plot"]]
  
  } else {
    
    plot <- ggsurvplot_facet(fit, data = data, palette = palette, facet.by = facet_var, censor = FALSE)
    
  }
  
  # Add plot options
  plot <- plot +

    plot_opts +

    xlab(x_lab) +

    ylab(y_lab)
  
  return(plot)
  
}

# Function to produce patchwork plot from a list of ggplot objects
make_patchwork_plot <- function(list,
                                title = NULL,
                                legend_position = NULL,
                                ...){
  
  # Combine plots using 'Reduce'
  patchwork <- Reduce(`+`, list) +
    
    # Add title
    plot_annotation(title = title) +
    
    # Plot layout options specified using ...
    plot_layout(...) &
    
    theme(legend.position = legend_position)
  
  return(patchwork)
  
}

# Function to plot bootstrap confidence intervals

make_plot_bootstrap_conf_int <- function(data_bootstrap_statistics,
                                         facet_var,
                                         binwidth,
                                         ncol,
                                         ggtitle){
  
  data_summary <- data_bootstrap_statistics %>%
    dplyr::summarise(lower_ci_lim = mean(lower_ci_lim),
              upper_ci_lim = mean(upper_ci_lim),
              point_estimate = mean(point_estimate),
              .by = {{facet_var}})
  
  plot_bootstrap_conf_int <- ggplot(data_bootstrap_statistics) +
    
    geom_histogram(aes(x = bootstrap_replications),
                   binwidth = binwidth,
                   colour = "white",
                   fill = "#0072B2") +
    
    facet_wrap(vars({{facet_var}}),
               ncol = ncol) +

    geom_vline(data = data_summary,
               aes(xintercept = lower_ci_lim),
               linetype = "dashed",
               colour = "#E69F00") +

    geom_vline(data = data_summary,
               aes(xintercept = upper_ci_lim),
               linetype = "dashed",
               colour = "#E69F00") +

    geom_vline(data = data_summary,
               aes(xintercept = point_estimate),
               linetype = "dashed") +

    plot_opts
  
  return(plot_bootstrap_conf_int)
  
}

# Function to plot survival curves from bootstrap samples with annotated confidence
# intervals for final period risk difference using empirical bootstrap method
make_plot_survival_curve_old <- function(data,
                                     time_var,
                                     survival_prob_var,
                                     survival_prob_difference_final_period_var,
                                     id_var,
                                     exposure_var,
                                     n_bootstrap_samples_to_plot,
                                     n_years_to_aggregate){
  
  # Change t variable to line up with aggregated periods
  data <- data %>% dplyr::mutate("{{time_var}}" := {{time_var}} + n_years_to_aggregate - 1)
  
  # Get point estimate for final period risk difference from original sample - id_var = 0 for main data.
  survival_prob_difference_point_estimate <- data %>% 
    dplyr::filter({{id_var}} == 0) %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}})) %>%
    pull(survival_prob_difference_final_period)
  
  # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
  # ID var != 0 for bootstrap results
  delta_survival_prob_difference_final_period <- data %>%
    dplyr::filter({{id_var}} != 0) %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}}),
                                                           .by = id) %>%
    dplyr::mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate) %>%
    arrange(survival_prob_difference_final_period) %>%
    pull(survival_prob_difference_final_period) %>%
    # Remove NAs
    {.[!is.na(.)]}
  
  # Extract lower and upper critical values defined as 2.5th and 97.5th percentiles of the data
  # (add in additional step to account for potential NAs and get 'conservative CIs' i.e. take floor of 2.5th
  # percentile and ceiling of 97.5th percentile). Note need to do B + 1 where B = # replicates
  lower_idx <- floor(0.025 * (length(delta_survival_prob_difference_final_period) + 1)) # Should give 25
  upper_idx <- ceiling(0.975 * (length(delta_survival_prob_difference_final_period) + 1)) # Should give 976

  delta_25 <- delta_survival_prob_difference_final_period[lower_idx]
  delta_975 <- delta_survival_prob_difference_final_period[upper_idx] 
  
  # Get upper and lower bounds on the confidence interval for the final period risk difference
  ci_lower_bound <- survival_prob_difference_point_estimate - delta_975
  ci_upper_bound <- survival_prob_difference_point_estimate - delta_25
  
  # Get label to put on plot
  plot_label <- paste("Final period risk difference (%):\n",
                      "Point estimate = ",
                      round(survival_prob_difference_point_estimate * 100, 2),
                      ", 95% CI = [",
                      round(ci_lower_bound * 100, 2),
                      ", ",
                      round(ci_upper_bound * 100, 2),
                      "]",
                      sep = "")
  
  # Make plot
  plot <- ggplot() +
    geom_line(data = dplyr::filter(data, {{id_var}} != 0 & {{id_var}} %in% sample(unique({{id_var}}), n_bootstrap_samples_to_plot)),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  group = interaction({{id_var}}, {{exposure_var}}),
                  colour = {{exposure_var}}),
              size = 0.1,
              alpha = 0.1) +
    geom_line(data = dplyr::filter(data, {{id_var}} == 0),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  colour = {{exposure_var}})) +
    geom_point(data = dplyr::filter(data, {{id_var}} == 0),
               aes(x = {{time_var}},
                   y = {{survival_prob_var}},
                   colour = {{exposure_var}})) +
    ylim(0.7,1) +
    xlim(0,max(pull(data, {{time_var}})) + 1) +
    plot_opts +
    scale_colour_manual(values = cbb_palette) +
    annotate("text",
             x = 0,
             y = 0.8,
             label = plot_label,
             hjust = 0,
             vjust = 0,
             size = 2.5)
  
  return(plot)
  
}

### Function to produce stratified survival curves by sex
make_plot_survival_curve_by_sex_old <- function(data,
                                     time_var,
                                     sex_var,
                                     survival_prob_var,
                                     survival_prob_difference_final_period_var,
                                     id_var,
                                     exposure_var,
                                     n_bootstrap_samples_to_plot,
                                     n_years_to_aggregate){
  
  # Change t variable to line up with aggregated periods
  data <- data %>% dplyr::mutate("{{time_var}}" := {{time_var}} + n_years_to_aggregate - 1)
  
  # Get point estimates for final period risk difference from original sample
  survival_prob_difference_point_estimate_male <- data %>% 
    dplyr::filter({{id_var}} == 0, {{sex_var}} == "Male") %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}})) %>%
    pull(survival_prob_difference_final_period)
  
  survival_prob_difference_point_estimate_female <- data %>% 
    dplyr::filter({{id_var}} == 0, {{sex_var}} == "Female") %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}})) %>%
    pull(survival_prob_difference_final_period)
  
  # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
  delta_survival_prob_difference_final_period_male <- data %>%
    dplyr::filter({{id_var}} != 0, {{sex_var}} == "Male") %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}}),
              .by = id) %>%
    dplyr::mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate_male) %>%
    arrange(survival_prob_difference_final_period) %>%
    pull(survival_prob_difference_final_period) %>%
    {.[!is.na(.)]}
  
  delta_survival_prob_difference_final_period_female <- data %>%
    dplyr::filter({{id_var}} != 0, {{sex_var}} == "Female") %>%
    dplyr::summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}}),
              .by = id) %>%
    dplyr::mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate_female) %>%
    arrange(survival_prob_difference_final_period) %>%
    pull(survival_prob_difference_final_period) %>%
    {.[!is.na(.)]}
  
  # Extract lower and upper critical values (account for potential NAs in the delta vector - see above function)
  lower_idx_male <- floor(0.025 * length(delta_survival_prob_difference_final_period_male) + 1)
  upper_idx_male <- ceiling(0.975 * length(delta_survival_prob_difference_final_period_male) + 1)
  delta_25_male <- delta_survival_prob_difference_final_period_male[lower_idx_male]
  delta_975_male <- delta_survival_prob_difference_final_period_male[upper_idx_male]
  
  lower_idx_female <- floor(0.025 * length(delta_survival_prob_difference_final_period_female) + 1)
  upper_idx_female <- ceiling(0.975 * length(delta_survival_prob_difference_final_period_female) + 1)
  delta_25_female <- delta_survival_prob_difference_final_period_female[lower_idx_female]
  delta_975_female <- delta_survival_prob_difference_final_period_female[upper_idx_female]

  # Get upper and lower bounds on the confidence interval for the final period risk difference
  ci_lower_bound_male <- survival_prob_difference_point_estimate_male - delta_975_male
  ci_upper_bound_male <- survival_prob_difference_point_estimate_male - delta_25_male
  ci_lower_bound_female <- survival_prob_difference_point_estimate_female - delta_975_female
  ci_upper_bound_female <- survival_prob_difference_point_estimate_female - delta_25_female
  
  # Get label to put on plot
  plot_label <- paste("Final period risk difference (%):\n",
                      "Male: Point estimate = ",
                      round(survival_prob_difference_point_estimate_male * 100, 2),
                      ", 95% CI = [",
                      round(ci_lower_bound_male * 100, 2),
                      ", ",
                      round(ci_upper_bound_male * 100, 2),
                      "]\n",
                      "Female: Point estimate = ",
                      round(survival_prob_difference_point_estimate_female * 100, 2),
                      ", 95% CI = [",
                      round(ci_lower_bound_female * 100, 2),
                      ", ",
                      round(ci_upper_bound_female * 100, 2),
                      "]",
                      sep = "")
  
  # Make plot
  plot <- ggplot() +
    geom_line(data = dplyr::filter(data, {{id_var}} != 0 & {{id_var}} %in% sample(unique({{id_var}}), n_bootstrap_samples_to_plot)),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  group = interaction({{id_var}}, {{exposure_var}}, {{sex_var}}),
                  colour = {{exposure_var}},
                  linetype = {{sex_var}}
                  ),
              size = 0.1,
              alpha = 0.1
              ) +
    geom_line(data = dplyr::filter(data, {{id_var}} == 0),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  colour = {{exposure_var}},
                  linetype = {{sex_var}}
                  )
              ) +
    geom_point(data = dplyr::filter(data, {{id_var}} == 0),
               aes(x = {{time_var}},
                   y = {{survival_prob_var}},
                   colour = {{exposure_var}},
                   linetype = {{sex_var}}
                   )) +
    ylim(0.7,1) +
    xlim(0,max(pull(data, {{time_var}})) + 1) +
    plot_opts +
    scale_colour_manual(values = cbb_palette) +
    annotate("text",
             x = 0,
             y = 0.8,
             label = plot_label,
             hjust = 0,
             vjust = 0,
             size = 2.5)
  
  return(plot)
  
}

make_plot_survival_curve <- function(results,
                                     time_var,
                                     outcome_var,
                                     group_var,
                                     conf_low_var,
                                     conf_high_var,
                                     mtp_labels){
  
  # Extract dataset of survival curve (should be first element in list)
  survival_curve <- results[[1]]
  
  plot <- survival_curve %>%
    
    ggplot(aes(x = {{time_var}}, 
               y = {{outcome_var}}*100, 
               group = factor({{group_var}}), 
               colour = factor({{group_var}}),
               fill = factor({{group_var}}))) +
    
    geom_point() + 
    
    geom_line() + 
    
    geom_ribbon(aes(ymin = {{conf_low_var}}*100, 
                    ymax = {{conf_high_var}}*100),
                colour = NA,
                alpha = 0.2) + 
    
    scale_colour_manual(values = cbb_palette,
                        labels = mtp_labels,
                        name = NULL) + 
    
    scale_fill_manual(values = cbb_palette,
                      labels = mtp_labels,
                      name = NULL) + 
    
    ylim(70, 100) + 
    xlim(0, 31) +
    
    labs(x = "Time",
         y = "Survival\nprobability") + 
    
    plot_opts
  
}

make_plot_survival_curve_by_sex <- function(results_male,
                                            results_female,
                                            time_var,
                                            outcome_var,
                                            group_var,
                                            conf_low_var,
                                            conf_high_var,
                                            mtp_labels){
  
  # Extract dataset of survival curve (should be first element in list)
  survival_curve_male <- results_male[[1]] %>% mutate(sex = "Male")
  survival_curve_female <- results_female[[1]] %>% mutate(sex = "Female")
  survival_curve <- bind_rows(survival_curve_male, survival_curve_female)
  
  plot <- survival_curve %>% 
    
    ggplot(aes(x = {{time_var}}, 
               y = {{outcome_var}}*100, 
               group = interaction(factor({{group_var}}), factor(sex)), 
               colour = factor({{group_var}}),
               fill = factor({{group_var}}),
               shape = sex)) +
    
    geom_point() + 
    
    geom_line() + 
    
    geom_ribbon(aes(ymin = {{conf_low_var}}*100, 
                    ymax = {{conf_high_var}}*100),
                colour = NA,
                alpha = 0.2) + 
    
    scale_colour_manual(values = cbb_palette,
                        labels = mtp_labels,
                        name = NULL) + 
    
    scale_fill_manual(values = cbb_palette,
                      labels = mtp_labels,
                      name = NULL) + 
    
    scale_linetype_discrete(name = NULL) +
    
    ylim(70, 100) + 
    xlim(0, 31) +
    
    guides(colour = guide_legend(position = "inside",
                                 theme = theme(legend.position.inside = c(0.85, 0.2)))) +
    
    labs(x = "Time",
         y = "Survival\nprobability") +
    
    plot_opts
  
}

make_plot_diff_survival_curve <- function(results,
                                          time_var,
                                          outcome_var,
                                          conf_low_var,
                                          conf_high_var){
  
  # Get vector of time periods & expand to size of results data
  time_vec <- results[[1]] %>% 
    dplyr::distinct({{time_var}}) %>% 
    dplyr::pull({{time_var}})
  
  time_vec <- rep(time_vec, nrow(results[[2]]) / length(time_vec))
  
  # Get survival prob diff data (should be second element in 'results')
  diff_survival_curve <- results[[2]] %>%
    
    dplyr::mutate(time = time_vec)
  
  diff_survival_curve %>%
    
    ggplot(aes(x = {{time_var}}, 
               y = {{outcome_var}}*100)) +
    
    geom_point(colour = "#E69F00") +
    
    geom_line(colour = "#E69F00") +
    
    geom_ribbon(aes(ymin = {{conf_low_var}}*100, 
                    ymax = {{conf_high_var}}*100),
                colour = NA,
                fill = "#E69F00",
                alpha = 0.2) +
    
    geom_hline(aes(yintercept = 0),
               colour = "lightgrey") +
    
    labs(x = "Time",
         y = "Survival\nprobability\ndifference") + 
    
    ylim(-5,5) +
    xlim(0,31) +
    
    plot_opts
  
}

diff_by_sex_data <- function(results_male,
                             results_female,
                             panel,
                             time_fun = identity){
  get_diff <- function(results, sex){
    times <- results[[1]] %>%
      dplyr::distinct(time) %>%
      dplyr::pull(time) %>%
      as.numeric() %>%
      time_fun()
    stopifnot(length(times) == nrow(results[[2]]))
    results[[2]] %>% dplyr::mutate(time = times, sex = sex, panel = panel)
  }
  dplyr::bind_rows(get_diff(results_female, "Female"),
                   get_diff(results_male, "Male"))
}

make_plot_diff_survival_curve_sex_grid <- function(data, y_limits = c(-5,5)) {
  data <- data %>%
    dplyr::mutate(dplyr::across(c(estimate, conf.low, conf.high), ~ .x * 100),
                  panel = factor(panel, levels = unique(panel)),
                  sex = factor(sex, levels = c("Female", "Male")))
  
  tags <- data %>%
    dplyr::distinct(panel, sex) %>%
    dplyr::arrange(panel, sex) %>%
    dplyr::mutate(tag = letters[dplyr::row_number()])
  
  row_labels <- data %>%
    dplyr::distinct(panel) %>%
    dplyr::mutate(sex = factor("Female", levels = c("Female", "Male")))
  
  ggplot(data, aes(x = time, y = estimate)) +
    geom_hline(yintercept = 0, colour = "lightgrey") +
    geom_ribbon(aes(ymin = conf.low, ymax = conf.high), fill = "#E69F00", colour = NA, alpha = 0.2) +
    geom_line(colour = "#E69F00") +
    geom_point(colour = "#E69F00") +
    geom_text(data = tags, aes(x = -Inf, y = Inf, label = tag),
              hjust = -0.6, vjust = 1.4, size = 4, inherit.aes = FALSE) +
    geom_text(data = row_labels, aes(x = 1, y = y_limits[1] + 0.07 * diff(y_limits), label = panel),
              hjust = 0, vjust = 0, size = 4, inherit.aes = FALSE) +
    facet_grid(rows = vars(panel), cols = vars(sex), labeller = labeller(panel = label_wrap_gen(width = 14))) +
    coord_cartesian(xlim = c(0, 31), ylim = y_limits) +
    labs(x = "Years since 1991 Census",
         y = "Survival\ndifference (pp)") +
    plot_opts +
    theme(strip.text = element_text(size = 11),
          strip.text.y = element_blank())
}