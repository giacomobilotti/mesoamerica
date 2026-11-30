### Figure 6 ----
# AF model results need to be stored locally 

library(tidyverse)
library(tidybayes)
library(ggdist)
library(bayesplot)
library(patchwork)
library(dplyr)

all_draws_df <- readRDS(targetdir, "rds", "all_draws_df.RDS")
all_yobs <- readRDS(targetdir, "rds", "all_yobs.RDS")
all_yrep <- readRDS(targetdir, "rds", "all_yrep.RDS")

# geology posteriors

geo_long <- all_draws_df |>
  dplyr::select(`Alluvium`, `Basalt Foothills`, `Conglomerate-Sandstone Foothills`,
         `Uplands`) |>
  pivot_longer(everything(), names_to = "geology", values_to = "value")

geo_medians <- geo_long |>
  group_by(geology) |>
  summarise(median_val = median(value), .groups = "drop")

p1 <- geo_long |>
  ggplot(aes(x = value, y = fct_reorder(geology, value))) +
  stat_halfeye(.width = c(0.66, 0.95), point_interval = median_qi, fill = "grey", 
               alpha = 0.5) +
  geom_text(
    data = geo_medians,
    aes(x = median_val, y = geology,
        label = round(median_val)),
    inherit.aes = FALSE,
    vjust = -1, size = 3
  ) +
  labs(x = "Persistence [years]", y = NULL) +
  theme_minimal(base_size = 9) +
  theme(legend.position = "none") +
  xlim(200,900)

# AF_area posterior

af_median <- median(all_draws_df$AF_area)

p2 <- all_draws_df |>
  ggplot(aes(x = AF_area)) +
  stat_halfeye(.width = c(0.66, 0.95), point_interval = median_qi,
               fill = "#5DADE2", alpha = .75, slab_colour = "#1B4F72", slab_linewidth = 0.3) +
  geom_vline(xintercept = af_median, colour = "#1B4F72",
             linetype = 1, linewidth = 0.7) +
  labs(x = "Area Acceleration Factor", y = "Density") +
  theme_minimal(base_size = 9)

# save
ggsave(
  filename = file.path("figures", "Figure_6.tiff"),
  plot     = (p2 | p1) +
    plot_annotation(tag_levels = "A") ,
  device   = "tiff",
  width    = 8, height = 4, units = "in",
  dpi      = 300 
)

### EXTRA plots ----
# Stability across iterations (geology)

# geo_stab <- geo_long |>
#   group_by(geology, mc_iteration) |>
#   median_qi(value, .width = 0.66) |>
#   ggplot(aes(x = value, y = mc_iteration, colour = geology)) +
#   geom_pointrange(aes(xmin = .lower, xmax = .upper), size = 0.25, fatten = 1) +
#   facet_wrap(~geology, scales = "free_x", nrow = 1) +
#   scale_colour_manual(values = c("#5DADE2", "#48C9B0", "#F5B041", "#AF7AC5")) +
#   labs(x = "posterior median (66% interval)", y = "mc_iteration") +
#   theme_minimal(base_size = 11) +
#   theme(legend.position = "none")

#  Posterior predictive check: obs vs rep, sample of mc_iterations

# sampled_its <- names(all_yrep)[c(1, 5, 10, 15, 20)]  # look at some random ones
# 
# ppc_plots <- map(sampled_its, function(it) {
#   y     <- all_yobs[[it]]
#   yrep  <- as.matrix(all_yrep[[it]])
#   ppc_dens_overlay(y = log1p(y), yrep = log1p(yrep)) +
#     labs(title = paste("mc_iteration", it)) +
#     theme_minimal(base_size = 10) +
#     theme(legend.position = "none")
# })
# 
# post <- wrap_plots(ppc_plots, nrow = 1)
