### Figure 7  ----
## Foundations, abandonments and CHURN 

targetdir <- file.path("data", "derived_data")

sites_processed <- read.csv(file.path(targetdir, "csv", "sites_processed.csv"))

# sites by period
allsites <- sites_processed  |>
  group_by(start, end) |>
  summarise(
    n = n()
  )

areas <- sites_processed |>
  group_by(Sitio) |>
  reframe(
    MaxArea = max(Area),
    lastArea = last(Area),
    start = max(start),
    end = min(end)
  ) 

losses <- areas |>
  group_by(end) |>
  summarise(
    loss = n()
  )

gains <- areas |>
  group_by(start) |>
  summarise(
    gains = n()
  )

losses <- left_join(
  allsites, losses, by = "end"
)

gains <-  left_join(
  allsites, gains, by = "start"
)

losses <- losses |>
  group_by(start, end, n, loss) |>
  reframe(perc = loss/n)

gains <- gains |>
  group_by(start, end, n, gains) |>
  reframe(perc_g = gains/n)

losses <- left_join(
  losses, gains, by = join_by("start", "end", "n")
)

transitions <- losses |>
  filter(end >= 431) |>
  arrange(desc(end))

transitions |>
  # select(start, end, n, loss, perc) |>
  mutate(
    #perc_l = scales::percent(perc, accuracy = 1),
     # perc_g = scales::percent(perc_g, accuracy = 1),
         start = bcad_to_bp(start, bc_to_bp = FALSE),
         end   = bcad_to_bp(end, bc_to_bp = FALSE),
         churn = loss + gains
  ) |>
  arrange(start) |>
  write.csv(file.path(targetdir, "csv", "transitions.csv"))

# # Define the shrink ratio
# shrink <- areas |>
#   mutate(
#     shrink_ratio = lastArea / MaxArea    # 1 = still at peak, <1 = shrunk, 0 = near-vanished
#   )
# 
# shrink <- left_join(
#   phases[,-c(3,5,6)],
#   shrink,
#   by = join_by("id" == "Sitio")
# )

## check some numbers
# change here to find the distribution in the sub-group you are interested
# shrink |>
#   filter(phases != 1, survival == 1) |> 
#   summarise(
#     med = median(shrink_ratio),
#     q025 = quantile(shrink_ratio, p = 0.025),
#     q10 = quantile(shrink_ratio, p = 0.10),
#     q25 = quantile(shrink_ratio, p = 0.25),
#     q40 = quantile(shrink_ratio, p = 0.40)
#   )

### Plot
# if results are stored locally you can load them and skip the lines creating the transitions object
transitions <- read.csv(file.path(targetdir, "csv", "transitions.csv"))

# Period labels — midpoint for x axis
transitions <- transitions |>
  filter(start < 1400) |>
  mutate(
    churn_p = (churn / n),
    mid   = (start + end) / 2,
    label = paste0(start, " to ", end),
    label = factor(label, levels = label)  # preserve order
  ) 

# Long format for gains/losses bars
bar_data <- transitions |>
  dplyr::select(label, mid, gains = perc_g, loss = perc) |>
  pivot_longer(c(gains, loss), names_to = "type", values_to = "value") |>
  mutate(
    value = if_else(type == "loss", -value, value),
    type  = factor(type, levels = c("gains", "loss"),
                   labels = c("Gains", "Losses"))
  )

# Colours
col_gain  <- "#1D9E75"
col_loss  <- "#D85A30"
col_churn <- "#7F77DD"

# Scale churn and perc_l to the bar axis range
scale_churn <- 1
scale_perc  <- 1
# if using absolute values uncomment the following lines and comment the 2 previous ones

# max_bar   <- max(transitions$perc_g)
# max_churn <- max(transitions$churn_p)
# max_perc  <- max(transitions$perc)

# scale_churn <- max_bar / max_churn
# scale_perc  <- max_bar / max_perc

# Horizon breaks fall between these period labels
# Find the numeric positions of the boundaries on the factor axis
period_levels <- levels(bar_data$label)
period_levels  # check the exact strings first

horizon_lines <- c(1, 3.5, 5.5, 7.5, 10.5)

horizon_labels <- tibble(
  x     = horizon_lines,
  label = c("Formative",
            "Formative | Teotihuacan",
            "Teotihuacan | Post-Teotihuacan",
            "Post-Teot. | Aztec Growth",
            "Aztec Growth | Imperial")
)

gg_churn <- ggplot() +
  geom_col(
    data = bar_data,
    aes(x = label, y = value, fill = type),
    width = 0.7, alpha = 0.85, show.legend = FALSE
  ) +
  geom_line(
    data = transitions,
    aes(x = label, y = churn_p * scale_churn, group = 1),
    color = col_churn, linewidth = 0.9, linetype = "dashed"
  ) +
  geom_point(
    data = transitions,
    aes(x = label, y = churn_p * scale_churn),
    color = col_churn, size = 2.5
  ) +
  geom_hline(yintercept = 0, color = "gray40", linewidth = 0.4) +
  scale_fill_manual(values = c("Gains" = col_gain, "Losses" = col_loss)) +
  scale_y_continuous(
    name = "Foundations / Abandonments",
    labels = abs,
    sec.axis = sec_axis(
      ~ . / scale_churn,
      name = "Total change rate (CHURN)",
      labels = scales::comma
    )
  ) +
  labs(x = NULL, fill = NULL) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x        = element_text(angle = 45, hjust = 1, size = 9),
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank(),
    legend.position    = "top",
    plot.title         = element_text(face = "bold"),
    plot.subtitle      = element_text(color = "gray40", size = 10)
  ) + 
  geom_vline(
    xintercept = horizon_lines,
    linetype   = "longdash",
    color      = "gray30",
    linewidth  = 0.6,
    alpha      = 0.7
  ) +
  annotate(
    "text",
    x        = horizon_lines,
    y        = max(transitions$perc_g) * -1.1,
    label    = c("Formative", "Teotihuacan", "Post-Teotihuacan", "Aztec Growth", "Aztec"),
    hjust    = -0.1,
    size     = 3,
    color    = "gray30",
    fontface = "italic"
  )

ggsave(gg_churn, filename = file.path("figures", "Figure_7.tif"), 
       width = 12, height = 7, device = tiff, dpi = 300)

