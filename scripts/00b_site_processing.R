### Script to pre-process and analyse the data ----
## no need to run it. results are provided in the repository.
# set up

library(sf)
library(dplyr)

targetdir <- file.path("data", "derived_data")

# load data
sites <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "yautepec_soil"
)

## there is a "wrong entry": Site 164 has two measurements during EPC, one of 0.5 ha and one of 25.6.
## The first is certainly wrong and needs to be removed. There are also two entries for the LF. 
## In this case they are closer to each other - 18 vs 22. the latter is retained.
sites <- sites[-c(1657, 1672),]

psites <- sites[sites$Area != 0,] |>
  # st_drop_geometry() |>
  dplyr::select(Sitio, Area, start, end, GEO = GEO_ZONE) |>
  group_by(Sitio) |>
  ## some sites have multiple non-contemporary phases. Split them into different sites (add a letter to ID)
  # calculate the gap. if start - previous end > 0 there is a phase jump
  arrange(start) |> # if BP use desc()
  mutate(gap = abs(start - lag(end))) # with BP lag(start) - end 

psites <- psites |>
  group_by(Sitio) |>
  mutate(
    occupation_period = cumsum(coalesce(gap > 0, FALSE)),
    Sitio = if_else(
      occupation_period > 0,
      paste0(Sitio, letters[occupation_period + 1]),
      as.character(Sitio)
    )
  ) |>
  dplyr::select(-c(occupation_period, gap)) |>  # remove helper column if you don"t need it
  ungroup()


psites$end <- psites$end - 1

psites$start <- bcad_to_bp(psites$start)
psites$end <- bcad_to_bp(psites$end)

# remove duplicates
psites <- psites[!duplicated(psites), ]
psites$Area <- round(psites$Area, 2)

## save results
write.csv(st_drop_geometry(psites), file.path(targetdir, "sites_processed.csv"))

st_write(
  psites,
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "sites_processed",
  append = FALSE
  )