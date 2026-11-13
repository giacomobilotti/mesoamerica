#### Load and convert data for further use ----
# the output data are provided as supplement. There is no need to run this script.

# load libraries
library(readxl)
library(sf)
library(dplyr)

# set up directories
sourcedir <- file.path('data', 'raw_data')
targetdir <- file.path('data', 'derived_data')

## Yautepec survey data ----

# data is stored with metadata from the source reference (Smith et al 2020) in the 
# Yautepec-Survey folder

# For the analyses, we will only need the data stored in the 2-PhaseRecode sheet 
# of the YV-DataTables-2020.xlsx

YV_Data <- read_excel(
  file.path(sourcedir, 'Yautepec-Survey', 'YV-DataTables-2020.xlsx'),
  sheet = "2-PhaseRecode"
  )

# # take a look
# View(YV_Data)

## convert to sf
# CRS is UTM system. Zone 14, WGS 1984, which is EPSG:32614 

YV_sf <- st_as_sf(YV_Data, coords = c('Este', 'Norte'), crs = st_crs(32614) )

## Assign absolute chronology (start/end)
# Chronology table after Smith et al 2020

chrono_tbl <- data.frame(
  Fase = c("Col", "S", "M", "A", "P", "EPC", "Lp2", "Lp1", "MP", "EP", "Epi",
           "LC", "MC", "EC", "TF", "LF", "MF", "EF"),
  start = c(1650, 1520, 1440, 1300, 1150, 850, 1440, 1300, 1150, 850, 600,
               450, 300, 200, -100, -500, -1100, -1500),
  end   = c(1820, 1650, 1520, 1440, 1300, 1150, 1520, 1440, 1300, 1150, 850,
               600, 450, 300, 200, -100, -500, -1100)
)

# join tables
YV_sf <- YV_sf |>
  left_join(chrono_tbl[, c("Fase", "start", "end")], by = "Fase")

for (f in list.files(file.path("scripts", "R"), full.names = TRUE, pattern = "\\.R$")) source(f)

YV_sf$start_bp <- bcad_to_bp(YV_sf$start)
YV_sf$end_bp <- bcad_to_bp(YV_sf$end)

## get soil data per site (stored as xls file)
shps <- list.files(file.path(sourcedir, 'sites_geology'), pattern = '\\.shp$')
YV_sites <- lapply(
  X = shps, 
  FUN = function(shp) {
    tmp <- st_read(
      file.path(sourcedir, 'sites_geology', shp))
    # if('SITE' %in% colnames(tmp)) {
    #   tmp$YVALL_ID <- tmp$SITE
    # } 
    # if('YV18_ID'  %in% colnames(tmp)) {
    #   tmp$YVALL_ID <- tmp$YV18_ID
    # }
    tmp <- tmp |>
      dplyr::select(ACAD_TEXT, GEO_ZONE)
    tmp$phase <- shp
    return(tmp)
  })
YV_sites <- do.call(rbind, YV_sites)

shp_sigla <- c(NA, 'EC', 'EF', 'EPC', 'Epi', 'LC', 'LF', 'A', 'MF', 'LF', 'P', 'TF', 'M')
for (i in 2:length(shps)) {
  YV_sites$Fase[YV_sites$phase == shps[i]] <- shp_sigla[i] 
}
YV_sites <- YV_sites[!is.na(YV_sites$Fase),]

# # Join to YV_sf
YV_sf_joined <- YV_sf |>
  # mutate(Sitio = as.character(Sitio))  |>
  # All rows of YV_sf are kept.
  # Columns from all_sheets_unique are added where 'Sitio' in YV_sf matches 'ID' in all_sheets_unique.
  left_join(st_drop_geometry(YV_sites), by = c("Sitio" = "ACAD_TEXT", "Fase" = "Fase"))

# Check the structure of the final joined sf object
# print(str(YV_sf_joined))

# fill NAs when possible
YV_sf_joined <- YV_sf_joined |>
  group_by(Sitio) |>
  mutate(GEO_ZONE = ifelse(is.na(GEO_ZONE), 
                           first(na.omit(GEO_ZONE)), 
                           GEO_ZONE)) |>
  ungroup()

YV_sf_joined <- st_join(
  YV_sf_joined, 
  soil |> dplyr::select(USO, USETYPE),  # adjust column names
  join = st_intersects
)

# save 
st_write(
  obj = YV_sf_joined, 
  dsn = file.path(targetdir, 'yautepec.gpkg'),
  layer = 'yautepec_soil',
  append = FALSE
)

## Survey area
# load area
area <- st_read(
  dsn = file.path(sourcedir, 'Yautepec-Survey', 'GIS-Files', 'sb1a.shp')
)
st_crs(area) <- st_crs(32614)
# save area 
st_write(
  obj = area, 
  dsn = file.path(targetdir, 'yautepec.gpkg'),
  layer = 'area',
  append = FALSE
)

## rivers
rivers <- st_read(
  dsn = file.path(sourcedir, 'Yautepec-Survey', 'GIS-Files', 'mainrvrs.shp')
)
st_crs(rivers) <- st_crs(32614)
# save rivers
st_write(
  obj = rivers, 
  dsn = file.path(targetdir, 'yautepec.gpkg'),
  layer = 'rivers',
  append = FALSE
)