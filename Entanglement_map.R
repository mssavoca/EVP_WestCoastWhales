
# ============================================================
# HUMPBACK WHALE ENTANGLEMENT MAP
#
# Single-panel map with adjacent marginal density
#
# Color = generalized fishery
# Circle = alive
# Triangle = dead
#
# Longitude: 130 W to 115 W
# Latitude: 30 N to 52 N
#
# Geographic features clipped to plotting extent
# Legends on right, ordered alphabetically
# ============================================================


# ============================================================
# PACKAGES
# ============================================================

library(ggplot2)
library(dplyr)
library(readr)
library(sf)
library(rnaturalearth)
library(maps)
library(scales)
library(stringr)
library(forcats)
library(grid)


# ============================================================
# LOAD DATA
# ============================================================

dat <- read_csv(
  "entanglement_reports_all.csv",
  show_col_types = FALSE
)


# ============================================================
# PLOT PARAMETERS
# ============================================================

lon_limits <- c(-130, -115)

lat_limits <- c(30, 52)

lon_breaks <- seq(-130, -115, by = 5)

lat_breaks <- seq(30, 50, by = 5)

point_alpha <- 0.65

point_size <- 1.75

density_adjust <- 1.2

density_fraction <- 0.25


# ============================================================
# CLEAN AND FILTER DATA
# ============================================================

entanglement_dat <- dat %>%
  
  filter(
    usable == TRUE,
    !is.na(latitude),
    !is.na(longitude),
    is.finite(latitude),
    is.finite(longitude)
  ) %>%
  
  mutate(
    
    # Generalized fishery categories
    
    Fishery = case_when(
      
      is.na(Entanglement_Fishery_general) |
        str_trim(Entanglement_Fishery_general) == "" ~
        "Unidentified",
      
      str_detect(
        Entanglement_Fishery_general,
        regex(
          "Dungeness crab commercial",
          ignore_case = TRUE
        )
      ) ~ "Dungeness crab commercial",
      
      TRUE ~ str_trim(
        as.character(Entanglement_Fishery_general)
      )
    ),
    
    # Animal status
    
    Animal_Status = case_when(
      
      str_detect(
        str_trim(Alive_Dead),
        regex("^Alive$", ignore_case = TRUE)
      ) ~ "Alive",
      
      str_detect(
        str_trim(Alive_Dead),
        regex("^Dead$", ignore_case = TRUE)
      ) ~ "Dead",
      
      TRUE ~ "Unknown"
    ),
    
    # --------------------------------------------------------
    # ALPHABETICAL FISHERY LEGEND ORDER
    # --------------------------------------------------------
    
    Fishery = factor(
      Fishery,
      levels = sort(unique(Fishery))
    ),
    
    Animal_Status = factor(
      Animal_Status,
      levels = c(
        "Alive",
        "Dead",
        "Unknown"
      )
    )
  )


# ============================================================
# HIGH-CONTRAST FISHERY COLORS
# ============================================================

fishery_colors <- c(
  
  "Unidentified"                = "#737373",
  "Dungeness crab commercial"   = "#D55E00",
  "Gillnet"                     = "#0072B2",
  "Spot prawn commercial"       = "#009E73",
  "Other"                       = "#332288",
  "Sablefish pot commercial"    = "#00A6D6",
  "Dungeness crab recreational" = "#E69F00",
  "Groundfish trawl"            = "#CC79A7",
  "Recreational (other)"        = "#B2182B",
  "Net"                         = "#667700"
  
)


# ============================================================
# CHECK FOR ADDITIONAL FISHERY CATEGORIES
# ============================================================

fishery_levels <- levels(
  entanglement_dat$Fishery
)

missing_fisheries <- setdiff(
  fishery_levels,
  names(fishery_colors)
)

if (length(missing_fisheries) > 0) {
  
  additional_colors <- setNames(
    
    grDevices::hcl.colors(
      length(missing_fisheries),
      palette = "Dark 3"
    ),
    
    missing_fisheries
  )
  
  fishery_colors <- c(
    fishery_colors,
    additional_colors
  )
  
  message(
    "Additional fishery categories assigned colors: ",
    paste(missing_fisheries, collapse = ", ")
  )
}


# ============================================================
# FILTER TO GEOGRAPHIC DOMAIN
#
# Map and density use exactly the same records.
# ============================================================

entanglement_plot_dat <- entanglement_dat %>%
  
  filter(
    
    between(
      longitude,
      lon_limits[1],
      lon_limits[2]
    ),
    
    between(
      latitude,
      lat_limits[1],
      lat_limits[2]
    )
  )


# ============================================================
# CHECK DATA
# ============================================================

cat(
  "Total spatially eligible records:",
  nrow(entanglement_dat),
  "\n"
)

cat(
  "Records within plotting domain:",
  nrow(entanglement_plot_dat),
  "\n"
)

cat(
  "Records outside plotting domain:",
  nrow(entanglement_dat) -
    nrow(entanglement_plot_dat),
  "\n"
)

cat("\nGeneralized fishery categories:\n")

print(
  sort(
    table(entanglement_plot_dat$Fishery),
    decreasing = TRUE
  )
)

cat("\nAnimal status:\n")

print(
  table(entanglement_plot_dat$Animal_Status)
)


# ============================================================
# WORLD LAND
# ============================================================

land <- rnaturalearth::ne_countries(
  scale = "medium",
  returnclass = "sf"
) %>%
  
  filter(
    admin %in% c(
      "United States of America",
      "Canada",
      "Mexico"
    )
  ) %>%
  
  st_transform(4326)


# ============================================================
# US STATE BOUNDARIES
# ============================================================

state_boundaries <- ggplot2::map_data(
  "state"
)


# ============================================================
# CALCULATE GAUSSIAN KERNEL DENSITY
#
# Evaluate across the entire latitude range,
# allowing natural tapering of the density tails.
# ============================================================

latitude_density <- density(
  
  entanglement_plot_dat$latitude,
  
  kernel = "gaussian",
  
  adjust = density_adjust,
  
  from = lat_limits[1],
  
  to = lat_limits[2],
  
  n = 1024,
  
  na.rm = TRUE
)


density_dat <- data.frame(
  
  latitude = latitude_density$x,
  
  density = latitude_density$y
)


# ============================================================
# DEFINE DENSITY PANEL WIDTH
#
# Density = 25%
# Map = 75%
# ============================================================

map_width <- diff(lon_limits)

density_width <-
  map_width *
  density_fraction /
  (1 - density_fraction)

density_baseline <- lon_limits[1]

density_left <-
  density_baseline - density_width

density_max <-
  max(density_dat$density) * 1.05


# ============================================================
# RESCALE DENSITY INTO AUXILIARY PLOT COORDINATES
#
# Density peaks extend outward to the left.
# ============================================================

density_dat <- density_dat %>%
  
  mutate(
    
    x_density =
      density_baseline -
      (density / density_max) *
      density_width,
    
    x_baseline =
      density_baseline
  )


# ============================================================
# DENSITY AXIS BREAKS
# ============================================================

density_breaks <- pretty(
  c(0, density_max),
  n = 3
)

density_breaks <- density_breaks[
  density_breaks > 0 &
    density_breaks <= density_max
]

density_axis <- data.frame(
  
  density = density_breaks,
  
  x =
    density_baseline -
    (density_breaks / density_max) *
    density_width,
  
  label = sprintf(
    "%.2f",
    density_breaks
  )
)


# ============================================================
# COMBINED AXIS BREAKS AND LABELS
# ============================================================

combined_breaks <- c(
  
  density_axis$x,
  
  lon_breaks
)

combined_labels <- c(
  
  density_axis$label,
  
  paste0(
    abs(lon_breaks),
    "\u00B0W"
  )
)


# ============================================================
# SINGLE-PANEL FIGURE
# ============================================================

p_final <- ggplot() +
  
  # ----------------------------------------------------------
# Land polygons
# ----------------------------------------------------------

geom_sf(
  data = land,
  fill = "grey95",
  color = NA
) +
  
  # ----------------------------------------------------------
# US state boundaries
# ----------------------------------------------------------

geom_path(
  
  data = state_boundaries,
  
  aes(
    x = long,
    y = lat,
    group = group
  ),
  
  color = "grey65",
  
  linewidth = 0.30
) +
  
  # ----------------------------------------------------------
# International boundaries and coastline
# ----------------------------------------------------------

geom_sf(
  data = land,
  fill = NA,
  color = "grey35",
  linewidth = 0.75
) +
  
  # ----------------------------------------------------------
# WHITE MASK FOR MARGINAL DENSITY REGION
#
# Prevent coastline or boundaries from entering
# the density panel.
# ----------------------------------------------------------

annotate(
  "rect",
  
  xmin = density_left,
  xmax = density_baseline,
  
  ymin = lat_limits[1],
  ymax = lat_limits[2],
  
  fill = "white",
  color = NA
) +
  
  # ----------------------------------------------------------
# Shaded outward-facing marginal density
# ----------------------------------------------------------

geom_ribbon(
  
  data = density_dat,
  
  aes(
    y = latitude,
    xmin = x_density,
    xmax = x_baseline
  ),
  
  orientation = "y",
  
  fill = "grey65",
  
  alpha = 0.85
) +
  
  # ----------------------------------------------------------
# Smooth density outline
# ----------------------------------------------------------

geom_path(
  
  data = density_dat,
  
  aes(
    x = x_density,
    y = latitude
  ),
  
  color = "grey25",
  
  linewidth = 0.65
) +
  
  # ----------------------------------------------------------
# Entanglement locations
#
# Unidentified fisheries plotted first within status.
# Dead animals plotted last.
# ----------------------------------------------------------

geom_point(
  
  data = entanglement_plot_dat %>%
    arrange(
      Animal_Status == "Dead",
      Fishery != "Unidentified"
    ),
  
  aes(
    x = longitude,
    y = latitude,
    color = Fishery,
    shape = Animal_Status
  ),
  
  size = point_size,
  
  alpha = point_alpha,
  
  stroke = 0.8
) +
  
  # ----------------------------------------------------------
# Shared boundary between density and map
# ----------------------------------------------------------

geom_vline(
  
  xintercept = density_baseline,
  
  color = "grey35",
  
  linewidth = 0.55
) +
  
  # ----------------------------------------------------------
# Fishery colors
#
# Legend follows alphabetical factor levels.
# ----------------------------------------------------------

scale_color_manual(
  
  values = fishery_colors,
  
  name = "Reported fishery",
  
  drop = TRUE
) +
  
  # ----------------------------------------------------------
# Animal status
# ----------------------------------------------------------

scale_shape_manual(
  
  values = c(
    "Alive" = 16,
    "Dead" = 17,
    "Unknown" = 4
  ),
  
  name = "Animal status"
) +
  
  # ----------------------------------------------------------
# Combined horizontal axis
# ----------------------------------------------------------

scale_x_continuous(
  
  breaks = combined_breaks,
  
  labels = combined_labels,
  
  expand = c(0, 0)
) +
  
  # ----------------------------------------------------------
# Shared latitude axis
# ----------------------------------------------------------

scale_y_continuous(
  
  breaks = lat_breaks,
  
  labels = function(x) {
    paste0(x, "\u00B0N")
  },
  
  expand = c(0, 0)
) +
  
  # ----------------------------------------------------------
# GEOGRAPHIC COORDINATES
#
# clip = "on" prevents geographic features from
# extending outside the plotting panel.
# ----------------------------------------------------------

coord_sf(
  
  crs = st_crs(4326),
  
  default_crs = st_crs(4326),
  
  xlim = c(
    density_left,
    lon_limits[2]
  ),
  
  ylim = lat_limits,
  
  expand = FALSE,
  
  clip = "on"
) +
  
  # ----------------------------------------------------------
# Axis titles
# ----------------------------------------------------------

labs(
  x = " ",
  y = "Latitude"
) +
  
  # ----------------------------------------------------------
# Legends on right
# ----------------------------------------------------------

guides(
  
  shape = guide_legend(
    
    order = 1,
    
    ncol = 1,
    
    override.aes = list(
      color = "grey20",
      size = 3,
      alpha = 1
    )
  ),
  
  color = guide_legend(
    
    order = 2,
    
    ncol = 1,
    
    override.aes = list(
      size = 3,
      alpha = 1,
      shape = 16
    )
  )
) +
  
  # ----------------------------------------------------------
# Theme
# ----------------------------------------------------------

theme_classic(base_size = 12) +
  
  theme(
    
    legend.position = "right",
    
    legend.box = "vertical",
    
    legend.box.just = "left",
    
    legend.title = element_text(
      face = "bold",
      size = 11
    ),
    
    legend.text = element_text(
      size = 10
    ),
    
    legend.key.size = grid::unit(
      0.45,
      "cm"
    ),
    
    legend.spacing.y = grid::unit(
      0.4,
      "cm"
    ),
    
    legend.box.spacing = grid::unit(
      0.35,
      "cm"
    ),
    
    axis.text.x = element_text(
      size = 10
    ),
    
    axis.text.y = element_text(
      size = 11
    ),
    
    axis.title.y = element_text(
      margin = margin(r = 8)
    ),
    
    axis.title.x = element_text(
      size = 12,
      margin = margin(t = 8)
    ),
    
    panel.border = element_rect(
      color = "grey40",
      fill = NA,
      linewidth = 0.5
    ),
    
    plot.margin = margin(
      t = 20,
      r = 20,
      b = 15,
      l = 15
    )
  )


# ============================================================
# ADD SEPARATE HORIZONTAL AXIS TITLES
#
# Replace the standard x-axis title with two titles
# centered beneath the density and map regions.
#
# This avoids using clip = "off".
# ============================================================

p_final_grob <- ggplotGrob(
  p_final
)

x_title_index <- which(
  p_final_grob$layout$name == "xlab-b"
)

stopifnot(length(x_title_index) == 1)

p_final_grob$grobs[[x_title_index]] <-
  
  grid::grobTree(
    
    # Density title
    grid::textGrob(
      
      label = "Density",
      
      x = grid::unit(
        density_fraction / 2,
        "npc"
      ),
      
      y = grid::unit(
        0.5,
        "npc"
      ),
      
      gp = grid::gpar(
        fontsize = 12
      )
    ),
    
    # Longitude title
    grid::textGrob(
      
      label = "Longitude",
      
      x = grid::unit(
        density_fraction +
          (1 - density_fraction) / 2,
        "npc"
      ),
      
      y = grid::unit(
        0.5,
        "npc"
      ),
      
      gp = grid::gpar(
        fontsize = 12
      )
    )
  )


# ============================================================
# PRINT FIGURE
# ============================================================

grid::grid.newpage()

grid::grid.draw(
  p_final_grob
)


# ============================================================
# SAVE HIGH-RESOLUTION PNG
# ============================================================

ggsave(
  
  "Humpback_entanglement_map_generalized.png",
  
  plot = p_final_grob,
  
  width = 11,
  
  height = 10,
  
  dpi = 600,
  
  bg = "white"
)


# ============================================================
# SAVE VECTOR PDF FOR MANUSCRIPT
# ============================================================

ggsave(
  
  "Humpback_entanglement_map_generalized.pdf",
  
  plot = p_final_grob,
  
  width = 11,
  
  height = 10,
  
  bg = "white"
)
