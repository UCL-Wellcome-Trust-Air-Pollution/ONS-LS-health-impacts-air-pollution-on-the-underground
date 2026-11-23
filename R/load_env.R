### Name: load_env
### Description: Loads environment variables such as plot themes, palettes, etc
### Author: CK
### Date created: 09-06-2025
### Date last modified: 09-06-2025

# Comments ---------------------------------------------------------------------



# Plot options -----------------------------------------------------------------

# Colour-blind friendly palette

loco_labels <- c(age = '"Age"',
                 sex = '"Sex"',
                 ethnicity = '"Ethnicity"',
                 tenure = '"Tenure"',
                 distance_to_work = '"Distance to work"',
                 long_term_illness = '"Long-term illness"',
                 car_access = '"Car access"',
                 econ_activity = '"Economic activity"',
                 social_class = '"Social class"',
                 marital_status = '"Marital status"',
                 pm25_a_mid = '"Ambient PM"[2.5]',
                 imd_quintile = '"IMD quintile"')

cbb_palette <- c("#0072B2",
                 "#E69F00",
                 "#009E73",
                 "#56B4E9",
                 "#000000",
                 "#F0E442",
                 "#D55E00",
                 "#CC79A7")

# Standard plot options --------------------------------------------------------

plot_opts <- list(
  
  # Main theme
  theme_minimal(),
  
  # Sub-options                
  theme(
    
    # Text options
    text = element_text(size = 12),
    axis.title = element_text(size = 14,
                             face = "bold"),
    
    # Axis options
    axis.title.y = element_text(angle = 0),
    
    # Legend options
    legend.position = "bottom"
    
        )
  )

# Heat map options -------------------------------------------------------------

heat_map_opts <- list(scale_fill_viridis_c(direction = -1))

# Table options (assume using gt/gtsummary package) ----------------------------
