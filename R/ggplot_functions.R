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
  
  # Generate variable name to pass to filter function
  first_census_wave_var <- englue("{{in_census_var}}_{{first_census_wave}}")
  second_census_wave_var <- englue("{{in_census_var}}_{{second_census_wave}}")
  
  # Generate variable names for plotting
  plot_var_first_census_wave <- englue("{{plot_var}}_{{first_census_wave}}")
  plot_var_second_census_wave <- englue("{{plot_var}}_{{second_census_wave}}")
  
  # Filter data to retain individuals present in both census waves with non-missing data
  data_filtered <- data %>%
    
    filter(
      .data[[first_census_wave_var]] == 1 &
        .data[[second_census_wave_var]] == 1 &
        !is.na(.data[[plot_var_first_census_wave]]) &
        !is.na(.data[[plot_var_second_census_wave]])
      )
  
  # Generate summary dataset of counts and proportions by `plot_var` and census wave - plot
  # var is a categorical variable
  data_for_plot <- data_filtered %>%
    
    # Absolute values
    summarise(
      n = n(),
              .by = c(!!sym(plot_var_first_census_wave),
                      !!sym(plot_var_second_census_wave))
      ) %>%
  
  # Proportions
  mutate(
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
    summarise(lower_ci_lim = mean(lower_ci_lim),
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
make_plot_survival_curve <- function(data,
                                     time_var,
                                     survival_prob_var,
                                     survival_prob_difference_final_period_var,
                                     id_var,
                                     exposure_var,
                                     n_bootstrap_samples_to_plot,
                                     n_years_to_aggregate){
  
  # Change t variable to line up with aggregated periods
  data <- data %>% mutate("{{time_var}}" := {{time_var}} + n_years_to_aggregate - 1)
  
  # Get point estimate for final period risk difference from original sample
  survival_prob_difference_point_estimate <- data %>% 
    filter({{id_var}} == "Apparent") %>%
    summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}})) %>%
    pull(survival_prob_difference_final_period)
  
  # Approximate distribution of x_bar - mu (defined as delta) using bootstrap replications
  delta_survival_prob_difference_final_period <- data %>%
    filter({{id_var}} != "Apparent") %>%
    summarise(survival_prob_difference_final_period = mean({{survival_prob_difference_final_period_var}}),
                                                           .by = id) %>%
    mutate(survival_prob_difference_final_period = survival_prob_difference_final_period - survival_prob_difference_point_estimate) %>%
    arrange(survival_prob_difference_final_period) %>%
    pull(survival_prob_difference_final_period)
  
  # Extract lower and upper critical values (defined exactly as 25th and 975th values in ordered list,
  # since we did 999 bootstraps :) )
  delta_25 <- delta_survival_prob_difference_final_period[25]
  delta_975 <- delta_survival_prob_difference_final_period[975] 
  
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
    geom_line(data = filter(data, {{id_var}} != "Apparent" & {{id_var}} %in% sample(unique({{id_var}}), n_bootstrap_samples_to_plot)),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  group = interaction({{id_var}}, {{exposure_var}}),
                  colour = {{exposure_var}}),
              size = 0.1,
              alpha = 0.1) +
    geom_line(data = filter(data, {{id_var}} == "Apparent"),
              aes(x = {{time_var}},
                  y = {{survival_prob_var}},
                  colour = {{exposure_var}})) +
    geom_point(data = filter(data, {{id_var}} == "Apparent"),
               aes(x = {{time_var}},
                   y = {{survival_prob_var}},
                   colour = {{exposure_var}})) +
    ylim(0.5,1) +
    xlim(0,26) +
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