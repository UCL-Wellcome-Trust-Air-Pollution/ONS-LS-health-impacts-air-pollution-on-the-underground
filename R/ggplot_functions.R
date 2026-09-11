### Name: ggplot_functions
### Description: List of functions for making custom ggplots
### Author: CK
### Date created: 09-06-2025
### Date last modified: 09-06-2025

# Comments ---------------------------------------------------------------------

# General utility functions for ggplot (survival curves, etc)

# Functions --------------------------------------------------------------------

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
               y = {{outcome_var}}, 
               group = factor({{group_var}}), 
               colour = factor({{group_var}}),
               fill = factor({{group_var}}))) +
    
    geom_point() + 
    
    geom_line() + 
    
    geom_ribbon(aes(ymin = {{conf_low_var}}, 
                    ymax = {{conf_high_var}}),
                colour = NA,
                alpha = 0.2) + 
    
    scale_colour_manual(values = cbb_palette,
                        labels = mtp_labels,
                        name = NULL) + 
    
    scale_fill_manual(values = cbb_palette,
                      labels = mtp_labels,
                      name = NULL) + 
    
    ylim(0.7, 1) + 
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
               y = {{outcome_var}}, 
               group = interaction(factor({{group_var}}), factor(sex)), 
               colour = factor({{group_var}}),
               fill = factor({{group_var}}),
               shape = sex)) +
    
    geom_point() + 
    
    geom_line() + 
    
    geom_ribbon(aes(ymin = {{conf_low_var}}, 
                    ymax = {{conf_high_var}}),
                colour = NA,
                alpha = 0.2) + 
    
    scale_colour_manual(values = cbb_palette,
                        labels = mtp_labels,
                        name = NULL) + 
    
    scale_fill_manual(values = cbb_palette,
                      labels = mtp_labels,
                      name = NULL) + 
    
    scale_linetype_discrete(name = NULL) +
    
    ylim(0.7, 1) + 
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
               y = {{outcome_var}})) +
    
    geom_point(colour = "#E69F00") +
    
    geom_line(colour = "#E69F00") +
    
    geom_ribbon(aes(ymin = {{conf_low_var}}, 
                    ymax = {{conf_high_var}}),
                colour = NA,
                fill = "#E69F00",
                alpha = 0.2) +
    
    geom_hline(aes(yintercept = 0),
               colour = "#0072B2") +
    
    labs(x = "Time",
         y = "Survival\nprobability\ndifference") + 
    
    ylim(-0.05,0.05) +
    xlim(0,31) +
    
    plot_opts
  
}