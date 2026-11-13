### Figures 2, SI 8, 12-13 and ----

# load libraries
library(sf)
library(tidyverse)
library(ggplot2)
library(ggsankey)
library(tmap)
library(car)
library(ggbeeswarm)

# set up directories
targetdir <- file.path("data", "derived_data")
sourcedir <- file.path("data", "raw_data")

# load data
sites <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "yautepec"
)
area <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "area"
)
rivers <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "rivers"
)
# calculate distance from rivers
sites$river <- st_distance(sites, st_union(rivers))
## there is a "wrong entry": Site 164 has two measurements during EPC, one of 0.5 ha and one of 25.6.
## The first is certainly wrong and needs to be removed. There are also two entries for the LF. 
## In this case they are closer to each other - 18 vs 22. the latter is retained.
sites <- sites[-c(1652, 1667),]

sites$Horizon <- ifelse(
  sites$start <= -500, "Formative Period",
  ifelse(
    sites$start >= -100 & sites$start <= 300, "Teotihuacan Period",
    ifelse(
      sites$start >= 450 & sites$start <= 850, "Post-Teotihuacan Period",
      ifelse(
        sites$start >= 1150 & sites$start <= 1300, "Aztec Growth Period",
        ifelse(
          sites$start == 1440, "Aztec Imperial Period", 
          ifelse(sites$start >= 1520, "Colonial Period", NA)
          )
        )
      )
    )
  )

phase_order <- c("Formative Period", "Teotihuacan Period",
                 "Post-Teotihuacan Period", "Aztec Growth Period",
                 "Aztec Imperial Period", "Colonial Period")

sites$Horizon <- factor(sites$Horizon, 
                         levels = phase_order, 
                         labels = phase_order)

#### Figure 2 ----
## Add boundaries 

coords <- st_coordinates(
  st_transform(
    st_centroid(
      area
    ),  4326
  )
)

# dem <- geodata::elevation_3s(lon = coords[1], lat = coords[2], path = tempdir())
# dem <- terra::crop(dem, terra::vect(st_transform(area, 4326))) 
# terra::writeRaster(dem, file.path(sourcedir, "dem.tif"))

dem <- terra::rast(file.path(sourcedir, "dem.tif"))

hill <- terra::shade(
  slope = terra::terrain(dem, v = "slope", unit = "radians"),
  aspect = terra::terrain(dem, v = "aspect", unit = "radians")
)
subhill <- terra::mask(
  hill, 
  terra::vect(st_transform(area, 4326))
)

boundaries <- st_read(
  dsn = file.path(targetdir, "boundaries.gpkg")
)
# subareas <- st_intersection(area, boundaries)
# subsites <- st_intersection(sites, subareas)

tm_sub <- tm_shape(hill) +
  tm_raster(col.scale = tm_scale_continuous(values = "grays"), col_alpha = .5, col.legend = tm_legend(show = FALSE)) +
  tm_shape(subhill) +
  tm_raster(col.scale = tm_scale_continuous(values = "grays"), col.legend = tm_legend(show = FALSE)) +
  tm_borders() +
  tm_shape(rivers) +
  tm_lines(col = "grey10", lwd = 1) +
  tm_shape(sites[sites$Horizon != "Colonial Period",]) +
  tm_dots(size = .15) +
  tm_scalebar(breaks = c(0,2.5,5), position = c("BOTTOM", "RIGHT")) +
  tm_shape(area, is.main= TRUE) +
  tm_borders( ) +
  tm_graticules(n.x = 3, n.y = 3, alpha = .2) +
  tm_layout(inner.margins = 0.005
            )

tmap_save(tm_sub, file.path("figures", "Figure_2.tif"), width = 5, height = 9, dpi = 300, device = tiff)

# EXSTRA 5 largest sites by period
# 
# largest_5 <- sites |>
#   group_by(Horizon) |>
#   arrange(desc(Area)) |>
#   slice(1:5)
# 
# largest_5$capital[largest_5$asent == "cab"] <- "Y" 
# largest_5$capital[!largest_5$asent == "cab"] <- "N" 
# 
# # save table 
# write.csv(
#   largest_5 |>
#     st_drop_geometry() |>
#     select(Sitio, Horizon, Area, Region) , 
#   file = file.path(targetdir, "csv", "largest_5.csv")
# )
# tm_large <- tm_shape(subareas, is.main= TRUE) +
#   tm_borders( col = "orangered", lwd = 1.5) +
#   tm_shape(area) +
#   tm_borders(lwd = 2) +
#   tm_shape(rivers) +
#   tm_lines(col = "navy", lwd = 2) +
#   tm_shape(sites[sites$Horizon != "Colonial Period",]) +
#   tm_dots(size = .1) +
#   tm_shape(largest_5[largest_5$Horizon != "Colonial Period",]) +
#   tm_bubbles(size = "Area", fill = "Region", shape = "capital",
#                shape.scale = tm_scale_categorical(values = c(21, 24)),
#                fill.scale = tm_scale_discrete(values = "area8d"), 
#              fill.legend = tm_legend(show = FALSE))  +
#   tm_facets(by = "Horizon", ncol = 3) +
#   tm_scalebar(breaks = c(0,2.5,5), position = c("BOTTOM", "RIGHT")) +
#   tm_graticules(n.x = 3, n.y = 3, alpha = .2) +
#   tm_layout(legend.position = tm_pos_out("right", "center"))
# 
# tmap_save(
#   tm_large, filename = file.path("figures", "3.size_1.tif"), width = 10, height = 12, dpi = 300, device = tiff
# )

#### Figure SI 12-13 ----

# create size class
sites$Size <- ifelse(
  sites$Area < 2, "Hamlet",
  ifelse(
    sites$Area >= 2 & sites$Area < 5, "Small Village",
    ifelse(
      sites$Area >= 5 & sites$Area <= 20, "Large Village",
      ifelse(
        sites$Area >= 20 & sites$Area < 100, "Town",
        ifelse(
          sites$Area >= 100, "City", NA)
        )
      )
    )
  )

# factorise
size_order <- c("Hamlet", "Small Village", "Large Village", "Town", "City")
sites$Size <- factor(sites$Size, 
                        levels = size_order, 
                        labels = size_order)


sites <- sites |>
  mutate(
    river_km = as.numeric(river) / 1000
  )


## plot

# Horizon colour palette (one per level)
horizon_colours <- c(
  "Formative Period"        = "#4dac26",
  "Teotihuacan Period"      = "#2166ac",
  "Post-Teotihuacan Period" = "#d6604d",
  "Aztec Growth Period"     = "#8073ac",
  "Aztec Imperial Period"   = "#e08214",
  "Colonial"                = "#878787"
)

## 12
gg_riv_vio <- ggplot(sites[sites$Horizon != "Colonial Period",], aes(x = Size, y = river_km, fill = Horizon, colour = Horizon)) +
  geom_violin(
    alpha      = 0.25,
    linewidth  = 0.4,
    width      = 0.85,
    draw_quantiles = 0.5         
  ) +
  geom_boxplot(
    width     = 0.2,
    alpha     = 0.6,
    linewidth = 0.45,
    outlier.size  = 0.8,
    outlier.alpha = 0.4,
    position  = position_dodge(width = 0)
  ) +
  
  facet_wrap(~ Horizon, ncol = 2, strip.position = "top") +
  
  scale_fill_manual(values   = horizon_colours, guide = "none") +
  scale_colour_manual(values = horizon_colours, guide = "none") +
  
  scale_x_discrete(labels = c(
    "Hamlet"        = "Hamlet",
    "Small Village" = "Small\nVillage",
    "Village"       = "Village",
    "Large Village" = "Large\nVillage",
    "Town"          = "Town"
  )) +
  
  scale_y_continuous(
    name   = "Distance from rivers (km)",
    labels = scales::label_number(accuracy = 0.1)
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.title.x     = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    panel.spacing    = unit(0.6, "lines"),
    plot.margin      = margin(8, 12, 8, 8)
  )

ggsave(filename = file.path("figures", "Figure_SI12.tif"), plot = gg_riv_vio,
       width = 9, height = 10, dpi = 300, device = tiff)

## 13
gg_riv_bub <- ggplot(sites[sites$Horizon != "Colonial Period",], aes(
  x      = as.numeric(river) / 1000,   # convert m → km
  y      = 0,
  size   = Size,
  colour = Horizon
)) +
  geom_beeswarm(
    groupOnX  = FALSE,
    cex       = 1.8,
    alpha     = 0.65,
    priority  = "density"
  ) +
  facet_grid(
    rows = vars(Horizon),
    cols = vars(Size),
    switch = "y"                  # Horizon labels on the left
  ) +
  # facet_wrap(~ Horizon, ncol = 1, strip.position = "right") +
  scale_colour_manual(values = horizon_colours, guide = "none") +
  scale_size_ordinal(
    range = c(0.8, 4.5),
    name  = "Site size"
  ) +
  scale_x_continuous(
    name   = "Distance from river (km)",
    labels = scales::label_number(accuracy = 0.1)
  ) +
  theme_classic(base_size = 12) +
  theme(
    axis.title.y       = element_blank(),
    axis.text.y        = element_blank(),
    axis.ticks.y       = element_blank(),
    axis.line.y        = element_blank(),
    strip.background   = element_blank(),
    strip.text         = element_text(face = "bold", hjust = 0),
    panel.spacing      = unit(0.3, "lines"),
    legend.position    = "bottom",
    legend.key         = element_blank(),
    plot.margin        = margin(8, 12, 8, 8)
  )

ggsave(filename = file.path("figures", "Figure_SI13.tif"), plot = gg_riv_bub,
       width = 14, height = 10, dpi = 300, device = tiff)

#### FIgure SI 8 ----

# use this for soil 
pnum_clean <- readRDS(file.path(targetdir, "rds", "pnum_master.RDS"))
sites <- pnum_clean[pnum_clean$iteration == 1,] # we do not care about persistence in that plot
sites$start <- bcad_to_bp(sites$start.y, bc_to_bp = FALSE)

## re run the size/horizon factorisations

# create size class
sites$Size <- ifelse(
  sites$Area < 2, "Hamlet",
  ifelse(
    sites$Area >= 2 & sites$Area < 5, "Small Village",
    ifelse(
      sites$Area >= 5 & sites$Area <= 20, "Large Village",
      ifelse(
        sites$Area >= 20 & sites$Area < 100, "Town",
        ifelse(
          sites$Area >= 100, "City", NA)
      )
    )
  )
)

sites$Horizon <- ifelse(
  sites$start <= -500, "Formative Period",
  ifelse(
    sites$start >= -100 & sites$start <= 300, "Teotihuacan Period",
    ifelse(
      sites$start >= 450 & sites$start <= 850, "Post-Teotihuacan Period",
      ifelse(
        sites$start >= 1150 & sites$start <= 1300, "Aztec Growth Period",
        ifelse(
          sites$start == 1440, "Aztec Imperial Period", 
          ifelse(sites$start >= 1520, "Colonial Period", NA)
        )
      )
    )
  )
)

sites$Horizon <- factor(sites$Horizon, 
                        levels = phase_order, 
                        labels = phase_order)


# factorise
size_order <- c("Hamlet", "Small Village", "Large Village", "Town", "City")
sites$Size <- factor(sites$Size, 
                     levels = size_order, 
                     labels = size_order)

set.seed(42)
sites <- sites |>
  mutate(
    jx = runif(n(), -0.4, 0.4),
    Size = factor(Size,
                  levels = c("Hamlet", "Small Village", "Village", "Large Village", "Town"),
                  ordered = TRUE
    )
  )

sites$geo <- ifelse(
  sites$GEO == "Alluvium", "Alluvium", ifelse(
    sites$GEO == "Conglomerate Foothills" | sites$GEO == "Conglomerate-Sandstone Foothills",
    "Conglomerate Foothills", ifelse(
      sites$GEO == "Basalt Foothills", "Basalt Foothills", "Hills-Mountains"
    )
  )
)

# gg_soil_bub <- ggplot(sites, aes(x = jx, y = Area, colour = geo, size = Size)) +
#   geom_point(alpha = 0.6) +
#   facet_wrap(~ Horizon, ncol = 3) +
#   scale_colour_brewer(palette = "Set2", name = "Geology") +
#   scale_size_ordinal(
#     name   = "Site size",
#     range  = c(0.8, 5)
#   ) +
#   scale_y_log10(
#     name   = "Area (ha)",
#     labels = scales::label_number(accuracy = 0.1)
#   ) +
#   theme_classic(base_size = 11) +
#   theme(
#     axis.title.x     = element_blank(),
#     axis.text.x      = element_blank(),
#     axis.ticks.x     = element_blank(),
#     axis.line.x      = element_blank(),
#     strip.background = element_blank(),
#     strip.text       = element_text(face = "bold"),
#     panel.spacing    = unit(0.6, "lines"),
#     legend.position  = "bottom",
#     legend.key       = element_blank(),
#     plot.margin      = margin(8, 12, 8, 8)
#   ) +
#   guides(
#     colour = guide_legend(override.aes = list(size = 3, alpha = 1), nrow = 1),
#     size   = guide_legend(nrow = 1)
#   )
#
# ggsave(filename = file.path("figures", "Figure_SI_bubsoil.tif"), plot = gg_soil_bub,
#        width = 14, height = 10, dpi = 300, device = tiff)

gg_soil_vio <- ggplot(sites[sites$Horizon != "Colonial Period",], aes(x = geo, y = Area, fill = Horizon, colour = Horizon)) +
  geom_violin(
    alpha      = 0.25,
    linewidth  = 0.4,
    width      = 0.85,
    draw_quantiles = 0.5          # median line inside violin
  ) +
  
  # box: IQR + outliers on top
  geom_boxplot(
    width     = 0.2,
    alpha     = 0.6,
    linewidth = 0.45,
    outlier.size  = 0.8,
    outlier.alpha = 0.4,
    position  = position_dodge(width = 0)
  ) +
  
  facet_wrap(~ Horizon, ncol = 2, strip.position = "top") +
  
  scale_fill_manual(values   = horizon_colours, guide = "none") +
  scale_colour_manual(values = horizon_colours, guide = "none") +
  
  scale_x_discrete(labels = c(
    "Hamlet"        = "Hamlet",
    "Small Village" = "Small\nVillage",
    "Village"       = "Village",
    "Large Village" = "Large\nVillage",
    "Town"          = "Town"
  )) +
  
  scale_y_log10(
    name   = "Area",
    labels = scales::label_number(accuracy = 0.1)
  ) +
  
  theme_classic(base_size = 12) +
  theme(
    axis.title.x     = element_blank(),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    panel.spacing    = unit(0.6, "lines"),
    plot.margin      = margin(8, 12, 8, 8),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(filename = file.path("figures", "Figure_SI8.tif"), plot = gg_soil_vio, 
       width = 9, height = 10, dpi = 300, device = tiff)