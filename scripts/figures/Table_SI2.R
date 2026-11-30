### SI Table 2 ----

targetdir <- file.path("data", "derived_data")

sites_dist <- readRDS(file.path(targetdir, "rds", "sites_dist.RDS"))


## top 5

top_5 <- sites_dist[sites_dist$iteration == 1,]

top_5 <- sites |>
  group_by(start.y) |>
  arrange(desc(Area)) |>
  slice(1:5)

top_5 |>
  dplyr::select(id, start.y, Area) |> 
  write.csv()

phases <- tibble::tribble(
  ~start.y, ~Period,              ~Phase,
  3449,     "Formative",          "EF",
  3049,     "Formative",          "MF",
  2449,     "Formative",          "LF",
  2049,     "Teotihuacan",        "TF",
  1750,     "Teotihuacan",        "EC",
  1650,     "Teotihuacan",        "MC",
  1500,     "Post-Teotihuacan",   "LC",
  1350,     "Post-Teotihuacan",   "Epi",
  1100,     "Post-Teotihuacan",   "EPC",
  800,      "Aztec Growth",       "P",
  650,      "Aztec Growth",       "A",
  510,      "Aztec Imperial",     "M"
)

# tab <- top_5 |>
#   dplyr::ungroup() |>
#   dplyr::arrange(start.y, dplyr::desc(Area)) |>
#   dplyr::group_by(start.y) |>
#   dplyr::mutate(rank = dplyr::row_number(),
#                 pct  = Area / max(Area) * 100,
#                 cell = sprintf("%s %.1f ha %.0f%%", id, Area, pct)) |>
#   dplyr::ungroup() |>
#   dplyr::left_join(phases, by = "start.y") |>
#   dplyr::select(Period, Phase, start.y, rank, cell) |>
#   tidyr::pivot_wider(names_from = rank, values_from = cell,
#                      names_prefix = "Rank ") |>
#   dplyr::arrange(dplyr::desc(start.y)) |>
#   dplyr::select(-start.y, -Period)
# 
# write.csv(t(tab), file = file.path(targetdir, "csv", "Table_SI2.csv"))

tab_long <- top_5 |>
  dplyr::ungroup() |>
  dplyr::arrange(dplyr::desc(start.y), dplyr::desc(Area)) |>
  dplyr::group_by(start.y) |>
  dplyr::mutate(Rank = dplyr::row_number(),
                `% of largest` = round(Area / max(Area) * 100, 1)) |>
  dplyr::ungroup() |>
  dplyr::left_join(phases, by = "start.y") |>
  dplyr::mutate(Phase = ifelse(Rank == 1, Phase, "")) |>   # show phase once
  dplyr::select(Period, Phase, Rank, `Site ID` = id,
                `Area (ha)` = Area, `% of largest`)

write.csv(tab_long, file = file.path(targetdir, "csv", "Table_SI2l.csv"))

