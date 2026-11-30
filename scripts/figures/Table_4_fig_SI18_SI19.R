### Table 4 ----
# forward continuity: sites that carry on from one phase to the other

targetdir <- file.path("data", "derived_data")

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

### Figure SI18 ----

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

ggsave(gg_tbl, filename = file.path("figures", "Figure_SI18.tiff"), width = 10, height = 5)

### Figure SI19 ---- 
# Drop the two colonial period
tbl_plot <- tbl_gr |> filter(start <= 1440)

# Scale factor that puts the growth rate on the same range as area
coef <- max(tbl_plot$Area) / max(abs(tbl_plot$annual_growth_rate), na.rm = TRUE)

gg_si19 <- ggplot(tbl_plot, aes(start)) +
  geom_hline(yintercept = 0, colour = "grey70") +
  geom_hline(yintercept = -375, colour = "grey70", alpha = .25) +
  geom_hline(yintercept = -500, colour = "grey70", alpha = .25) +
  geom_hline(yintercept = -625, colour = "grey70", alpha = .25) +
  geom_hline(yintercept = -750, colour = "grey70", alpha = .25) +
  geom_point(aes(y = Area), colour = "#1E4D52") +
  geom_line(aes(y = Area), colour = "#1E4D52", linewidth = 1) +
  geom_line(aes(y = annual_growth_rate * coef),
            colour = "#B8391F", linewidth = 1, na.rm = TRUE) +
  geom_point(aes(y = annual_growth_rate * coef),
             colour = "#B8391F", size = 2, na.rm = TRUE) +
  scale_y_continuous(
    name = "Total settled area (ha)",
    breaks = seq(0, 1000, by = 250),
    sec.axis = sec_axis(~ . / coef,
                        name = "Annual growth rate (% per year)",
                        labels = label_percent(accuracy = 0.1),
                        breaks = seq(-.01,.01, by = 0.005))
  ) +
  scale_x_continuous(breaks = seq(-1500, 1500, by = 500)) +
  labs(x = "Year (BCE/CE)") +
  theme(axis.title.y.right = element_text(colour = "#B8391F"),
        axis.text.y.right  = element_text(colour = "#B8391F"))

ggsave(gg_si19, filename = file.path("figures", "Figure_SI19.tiff"), width = 10, height = 5)