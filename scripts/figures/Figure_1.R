#### Figure 1 ####

# load libraries
library(tmap)
library(sf)
library(grid)
library(maps)

# set up directories
sourcedir <- file.path("data", "raw_data")
targetdir <- file.path("data", "derived_data")

#### Yautepec Survey data ----
# load data
survey <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "yautepec"
)
# area
area <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "area"
)
# area for inset map
survey_loc <- terra::ext(survey) |>
  terra::vect() |>
  st_as_sf()
st_crs(survey_loc) <- st_crs(survey)

# mexico states for plotting 
mexico <- rnaturalearth::ne_states(country = "Mexico", returnclass = "sf")

# mexican cities

data(world.cities)

cities <- world.cities |> 
  dplyr::filter(country.etc == "Mexico" & pop > 20000) |>
  st_as_sf(coords = c("long", "lat"), crs = st_crs(4326)) 

local_cities <- cities |>
  st_crop(st_bbox(st_buffer(st_transform(survey_loc, 4326), 3.5e+04)))

# data from https://www.datos.gob.mx/organization/sepomex?res_format=SHP
morelos <- st_read(file.path(sourcedir, "CP_Mor", "CP_Mor.shp")) |> 
  st_union()

local_cities$id[local_cities$name %in% c("Jiutepec", "Cuernavaca", "Yautepec", "Cuautla")] <- 1:4

# plot location of the survey in Mexico
main_map <- tm_shape(morelos) +
  tm_fill(col = "black") +
  # tm_text(
  #   text = "name",
  #   # col = "brown",
  #   size = .8,
  #   xmod = 4.25,
  #   ymod = -3
  # ) +
  tm_shape(area) +
  tm_polygons(fill = "brown2", fill_alpha = .25) +
  tm_scalebar(breaks = c(0,25,50), position = c("LEFT", "BOTTOM"), text.size = .85) +
  tm_graticules(x = c(-99.25, -98.75), y = c(18.5, 19), 
                alpha = .5) +
  tm_shape(local_cities[local_cities$name %in% c("Jiutepec", "Cuernavaca", "Yautepec", "Cuautla"),]) +
  tm_dots(size = .35, shape = 19) +
  tm_text(
    text = "id",
    ymod = -.5,
    xmod = -.5,
    size = 1,
    col = "grey25",
    options =  opt_tm_text(remove_overlap = TRUE)
  ) +
  tm_layout(inner.margins = .05)

# Inset map (overview)
ext_in <- terra::ext(st_buffer(survey_loc, 3.5e+04)) |>
  terra::vect() |>
  st_as_sf()
st_crs(ext_in) <- st_crs(survey_loc)

inset_map <- tm_shape(mexico) +
  tm_polygons(fill = "grey90", col = "white") +
  tm_shape(ext_in) +
  tm_borders(fill = "red2", fill_alpha = .75) +
  tm_scalebar(breaks = c(0, 500, 1000), position = c("LEFT", "BOTTOM")) +
  tm_layout(bg.color = "white", frame = FALSE, bg.alpha = .5)

# Save 
tiff(filename = file.path("figures", "Figure_1.tif"), width = 8, height = 6, units = "in", res = 300)
main_map
print(inset_map, vp = viewport(x = 0.745, y = 0.8525, width = 0.25, height = 0.25))
dev.off()