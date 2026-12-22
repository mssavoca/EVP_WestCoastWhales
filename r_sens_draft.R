# ============================================================
# r x H SENSITIVITY SURFACE
#
# How does the 200-year population outcome depend jointly on:
#
#   1. population productivity (r)
#   2. sustained annual anthropogenic mortality (H)
#
# r <= 0 is not explored because, with H > 0, the model has
# no positive sustainable equilibrium under those conditions.
# ============================================================

# ============================================================
# CLEAN r x H SENSITIVITY SURFACE
# ============================================================

library(ggplot2)
library(dplyr)
library(scales)


# ============================================================
# PARAMETERS
# ============================================================

N0 <- 4973
K  <- 6000

iso_breaks <- c(
  500,
  1000,
  2000,
  3000,
  4000,
  4900
)


# ============================================================
# CLEAN SURFACE DATA
#
# Make sure there is exactly ONE value for each r x H
# combination.
# ============================================================

surface_plot_data <-
  
  surface_results %>%
  
  group_by(
    r,
    H
  ) %>%
  
  summarise(
    
    final_population =
      mean(
        final_population,
        na.rm = TRUE
      ),
    
    .groups =
      "drop"
  ) %>%
  
  arrange(
    H,
    r
  )


# ============================================================
# LABEL POSITIONS
#
# These are the locations where the labels will be placed.
# They are intentionally spread across the figure.
# ============================================================

label_positions <- data.frame(
  
  population = iso_breaks,
  
  label_r = c(
    0.035,   # 500
    0.085,   # 1,000
    0.045,   # 2,000
    0.116,   # 3,000
    0.115,   # 4,000
    0.115    # 4,900
  ),
  
  label_H = c(
    80,     # 500
    160,     # 1,000
    95,      # 2,000
    165,     # 3,000
    135,     # 4,000
    80       # 4,900
  )
)


# ============================================================
# FIND APPROXIMATE POINT ON EACH ISO-LINE
#
# We identify the modeled grid point closest to the desired
# population level and close to the desired r value.
#
# This is only used for the short connector line.
# ============================================================

connector_points <-
  
  bind_rows(
    
    lapply(
      
      seq_along(iso_breaks),
      
      function(i) {
        
        this_population <-
          iso_breaks[i]
        
        this_r <-
          label_positions$label_r[i]
        
        surface_plot_data %>%
          
          mutate(
            
            population_distance =
              abs(
                final_population -
                  this_population
              ),
            
            r_distance =
              abs(
                r -
                  this_r
              )
            
          ) %>%
          
          arrange(
            
            population_distance,
            r_distance
            
          ) %>%
          
          slice(1) %>%
          
          mutate(
            
            population =
              this_population,
            
            label_r =
              label_positions$label_r[i],
            
            label_H =
              label_positions$label_H[i]
          )
      }
    )
  )


# ============================================================
# FIGURE
# ============================================================

p_r_surface <-
  
  ggplot(
    
    surface_plot_data,
    
    aes(
      
      x =
        r,
      
      y =
        H,
      
      fill =
        final_population
      
    )
    
  ) +
  
  
  # ==========================================================
# POPULATION SURFACE
# ==========================================================

geom_tile() +
  
  
  # ==========================================================
# POPULATION ISO-LINES
#
# IMPORTANT:
# x, y AND z are explicitly supplied here.
# ==========================================================

geom_contour(
  
  aes(
    
    x =
      r,
    
    y =
      H,
    
    z =
      final_population
    
  ),
  
  breaks =
    iso_breaks,
  
  color =
    "grey20",
  
  linewidth =
    0.55
) +
  
  
  # ==========================================================
# CONNECTOR LINES
# ==========================================================

geom_segment(
  
  data =
    connector_points,
  
  aes(
    
    x =
      r,
    
    y =
      H,
    
    xend =
      label_r,
    
    yend =
      label_H
    
  ),
  
  inherit.aes =
    FALSE,
  
  color =
    "grey20",
  
  linewidth =
    0.35
) +
  
  
  # ==========================================================
# ISO-LINE LABELS
# ==========================================================

geom_label(
  
  data =
    label_positions,
  
  aes(
    
    x =
      label_r,
    
    y =
      label_H,
    
    label =
      comma(
        population
      )
    
  ),
  
  inherit.aes =
    FALSE,
  
  size =
    3.5,
  
  label.size =
    0.25,
  
  fill =
    alpha(
      "white",
      0.90
    ),
  
  color =
    "grey15",
  
  label.padding =
    unit(
      0.12,
      "lines"
    )
) +
  
  
  # ==========================================================
# COLLAPSE / EXTINCTION
# ==========================================================

annotate(
  
  "text",
  
  x =
    0.012,
  
  y =
    175,
  
  label =
    "COLLAPSE /\nEXTINCTION",
  
  fontface =
    "bold",
  
  size =
    5.0,
  
  color =
    "grey15",
  
  hjust =
    0
) +
  
  
  # ==========================================================
# PERSISTENCE
# ==========================================================

annotate(
  
  "text",
  
  x =
    0.100,
  
  y =
    53,
  
  label =
    "PERSISTENCE",
  
  fontface =
    "bold",
  
  size =
    5.0,
  
  color =
    "grey15",
  
  hjust =
    0.5
) +
  
  
  # ==========================================================
# COLOR SCALE
# ==========================================================

scale_fill_gradient2(
  
  low =
    "#B45F5F",
  
  mid =
    "#B9A8AE",
  
  high =
    "#557A9B",
  
  midpoint =
    2500,
  
  limits =
    c(
      0,
      6000
    ),
  
  oob =
    scales::squish,
  
  breaks =
    c(
      0,
      1000,
      2000,
      3000,
      4000,
      5000,
      6000
    ),
  
  labels =
    comma,
  
  name =
    "Population\nafter 200 years"
) +
  
  
  # ==========================================================
# X AXIS
# ==========================================================

scale_x_continuous(
  
  breaks =
    seq(
      0,
      0.12,
      by =
        0.02
    ),
  
  labels =
    number_format(
      accuracy =
        0.01
    ),
  
  expand =
    expansion(
      mult =
        c(
          0,
          0
        )
    )
) +
  
  
  # ==========================================================
# Y AXIS
# ==========================================================

scale_y_continuous(
  
  breaks =
    seq(
      20,
      200,
      by =
        20
    ),
  
  expand =
    expansion(
      mult =
        c(
          0,
          0
        )
    )
) +
  
  
  # ==========================================================
# PLOT WINDOW
# ==========================================================

coord_cartesian(
  
  xlim =
    c(
      0,
      0.12
    ),
  
  ylim =
    c(
      20,
      200
    ),
  
  expand =
    FALSE
) +
  
  
  # ==========================================================
# LABELS
# ==========================================================

labs(
  
  title =
    "Population persistence depends jointly on productivity and anthropogenic mortality",
  
  subtitle =
    paste0(
      "Population after 200 years; ",
      "N₀ = ",
      comma(N0),
      "; K = ",
      comma(K)
    ),
  
  x =
    "Annual population growth parameter (r)",
  
  y =
    "Annual anthropogenic mortality (whales/year)"
) +
  
  
  # ==========================================================
# THEME
# ==========================================================

theme_classic(
  
  base_size =
    13
  
) +
  
  theme(
    
    plot.title =
      element_text(
        face =
          "bold",
        size =
          16
      ),
    
    plot.subtitle =
      element_text(
        size =
          10.5
      ),
    
    legend.title =
      element_text(
        face =
          "bold"
      )
  )


# ============================================================
# PRINT
# ============================================================

p_r_surface