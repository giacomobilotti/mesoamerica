### Create persistence density plots (fig.3 and SI 5) ----

library(ggplot2)
library(dplyr)

targetdir <- file.path("data", "derived_data")

pnum_clean <- readRDS(file.path(targetdir, "rds",  "sites_dist.RDS"))

#### Figure 3 ----

# Create site averages with proper phase
avg_pers <- pnum_clean |>
  filter( # it should not be needed, but extra safety...
    !is.na(persistence),
  ) |>
  group_by(id) |>
  reframe(
    persistence = mean(persistence),
    low = quantile(persistence, probs = .025),
    high = quantile(persistence, probs = .975),
    chron_phase = first(chron_phase),
    start_date = first(start.x),
    survival = first(survival)
  ) 

pnum_clean |>
  filter( # it should not be needed, but extra safety...
    !is.na(persistence),
  ) |>
  group_by(id) |>
  reframe(
    persistence = mean(persistence),
    low = quantile(persistence, probs = .025),
    high = quantile(persistence, probs = .975),
    chron_phase = first(chron_phase),
    start_date = first(start.x),
    survival = first(survival)
  ) 

## now we have the sampled persistence of the censored sites and the sampled average in general

# but let"s plot also the "pre-censored handled data"
predata <- st_read(
  dsn = file.path(targetdir, "yautepec.gpkg"),
  layer = "sites_processed"
)

occupation <- predata |>
  st_drop_geometry() |>
  group_by(Sitio) |>
  reframe(
    raw = max(start, na.rm = TRUE) - min(end, na.rm = TRUE)
  ) 
# for global duration we need only one entry per site

avg_pers$occupation[avg_pers$survival == 0] <-  avg_pers$start_date[avg_pers$survival == 0] - 431
avg_pers$occupation[is.na(avg_pers$occupation)] <- avg_pers$persistence[is.na(avg_pers$occupation)]

avg_pers <- left_join(
  avg_pers, occupation, by = join_by("id" == "Sitio")
)
# 0 = alive
# only plot the surviving sites occupation (pre-sampled)

plot_df <- bind_rows(
  avg_pers |>
    transmute(value = persistence, group = "Post-sampling"),
  avg_pers |>
    transmute(value = occupation, group = "Pre-sampling (right-censored)"),
  avg_pers |>
    transmute(value = raw, group = "Raw")
)

## plot occupation and persistence (occupation is pre-treatment)
# add one line with raw date (grey and light)

p_lengths <- predata |>
  group_by(start, end) |>
  reframe(
    start = first(start),
    end = first(end),
    period_l = start - end) |>
  dplyr::select(period_l) 

gg_dens <- ggplot(plot_df, aes(x = value, colour = group, linetype = group)) +
  # geom_vline(xintercept = p_lengths$period_l, linetype = "dashed", alpha = .4, linewidth = .5) +
  geom_density(linewidth = 1.25) +
  scale_colour_manual(
    values = c(
      "Raw"                           = "#bbbbbb",
      "Pre-sampling (right-censored)" = "#d6604d",
      "Post-sampling"                 = "#2166ac"
    )
  ) +
  scale_linetype_manual(
    values = c(
      "Raw"                           = "dashed",
      "Pre-sampling (right-censored)" = "solid",
      "Post-sampling"                 = "solid"
    )
  ) +
  labs(
    x        = "Duration",
    y        = "Density",
    colour   = NULL,
    linetype = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position      = c(0.97, 0.97),
    legend.justification = c("right", "top"),
    legend.background    = element_blank(),
    legend.key           = element_blank(),
    axis.line            = element_line(colour = "black"),
    plot.margin          = margin(8, 12, 8, 8)
  ) 

ggsave(gg_dens, filename = file.path("figures", "Figure_3.tif"), width = 12, height = 7,
       dpi = 300, device = tiff)

# save as table
density_summary <- plot_df |>
  group_by(group) |>
  summarise(
    n = n(),
    mean = mean(value, na.rm = TRUE),
    median = median(value, na.rm = TRUE),
    sd = sd(value, na.rm = TRUE),
    q025 = quantile(value, 0.025, na.rm = TRUE),
    q975 = quantile(value, 0.975, na.rm = TRUE)
  )

write.csv(
  density_summary,
  file.path(targetdir, "csv",  "Table_2.csv"),
  row.names = FALSE
)

#### Figure SI5 ----

si_plot_df <- bind_rows(
  # avg_pers |>
  #   filter(survival == 1) |>
  #   transmute(value = persistence, group = "Non-censored"),
  avg_pers |>
    filter(survival == 0) |>
    transmute(value = persistence, group = "Sampled"),
  avg_pers |>
    filter(survival == 0) |>
    transmute(value = occupation, group = "Pre-sampled (right-censored)")
)


gg_dens_si <- ggplot(si_plot_df, 
                  aes(x = value, colour = group, linetype = group)) +
  geom_density(linewidth = 1.25) +
  scale_colour_manual(
    values = c(
      # "Non-censored"                 = "#2166ac",
      "Sampled"           = "#4dac26",
      "Pre-sampled (right-censored)" = "#d6604d"
    )
  ) +
  scale_linetype_manual(
    values = c(
      # "Non-censored"                 = "solid",
      "Sampled"           = "solid",
      "Pre-sampled (right-censored)" = "solid"
    )
  ) +
  labs(
    x        = "Duration",
    y        = "Density",
    colour   = NULL,
    linetype = NULL
  ) +
  theme_classic(base_size = 13) +
  theme(
    legend.position      = c(0.97, 0.97),
    legend.justification = c("right", "top"),
    legend.background    = element_blank(),
    legend.key           = element_blank(),
    axis.line            = element_line(colour = "black"),
    plot.margin          = margin(8, 12, 8, 8)
  )

ggsave(gg_dens_si, filename = file.path("figures", "Figure_SI5.tif"), width = 12, height = 7,
       dpi = 300, device = tiff)
