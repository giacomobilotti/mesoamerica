### table 4 ----
# forward continuity: sites that carry on from one phase to the other

library(dplyr)

tbl_sites <- sf::st_read(
    dsn = file.path(targetdir, 'yautepec.gpkg'),
    layer = 'yautepec_soil'
  ) |>
  sf::st_drop_geometry() |>
  dplyr::select(Sitio, Fase, Area, start, end, start_bp, end_bp)

phases <- tbl_sites |>
  ungroup() |>
  distinct(Fase, start_bp) |>
  arrange(desc(start_bp)) |>
  mutate(next_phase = lead(Fase))

tbl_sites <- tbl_sites |>
  ungroup() |>
  distinct(Sitio, Fase) |>
  left_join(phases[c("Fase", "start_bp", "next_phase")], by = "Fase") |>
  left_join(distinct(tbl_sites, Sitio, Fase) |> mutate(continues = TRUE),
            by = c("Sitio", "next_phase" = "Fase")) |>
  filter(!is.na(next_phase)) |>
  group_by(Fase, start_bp) |>
  summarise(n_sites = n(),
            n_continue = sum(!is.na(continues)),
            pct_continue = 100 * n_continue / n_sites,
            .groups = "drop") |>
  arrange((start_bp)) |>
  filter(Fase != "S") |>
  mutate(start = bcad_to_bp(start_bp, bc_to_bp = FALSE)) |>
  dplyr::select(Phase = Fase, start, Sites = n_sites, Continuity = pct_continue) 

tbl_gr <- read.csv(file.path(targetdir, "csv", "total_growth_rates.csv")) |>
  dplyr::select(start, Area, annual_growth_rate)

left_join(tbl_sites, tbl_gr, by = "start") |>
  write.csv(file.path(targetdir, "csv", "table_4.csv"))

### SI figure 10 ----

tbl_sites <- tbl_sites |>
  mutate(
    mid = start - (start - lag(start))/2
  )

gg_tbl <- ggplot(tbl_sites[tbl_sites$start < 1400,]) +
  geom_line(aes(x = mid, y = Continuity)) +
  geom_area(aes(x = mid, y = Sites/2.5), fill = "lightblue", alpha = .25, col = "navy", lwd = .1) +
  geom_point(aes(x = mid, y = Continuity)) +
  scale_x_continuous(breaks = tbl_sites$start[-c(1,3,6,8)])  +
  scale_y_continuous(sec.axis = sec_axis(name = "Site number", transform = ~. *2.5)) +
  xlab("Date (BCE/CE)") +
  ylab("Forward continuity (%)") +
  theme_minimal()

ggsave(gg_tbl, filename = file.path("figures", "SI_10.png"), width = 10, height = 5)
