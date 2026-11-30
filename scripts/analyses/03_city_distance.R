### This script reproduces the results presented in section 3.C in the paper and 2.3 in the SI -----

# Here you can find all information about the models, including prior and posterior predictive checks

# set up
library(brms)
library(tidybayes)
library(ggplot2)
library(dplyr)
library(patchwork)
library(modelr)

targetdir <- file.path("data", "derived_data")

# base model

# prior intercept: normal(6,2) this means that ranges from ~50 years exp(4) to almost 3000 - exp(8)
# median is set to ~ 400 years exp(6)

sites_dist <- readRDS(file.path(targetdir, "rds", "sites_dist.RDS"))


# priors
priors_v1 <- c(
  prior(normal(6, 2),     class = Intercept),
  prior(normal(0, 1),     class = b),
  prior(exponential(0.5), class = sigma),
  prior(exponential(0.5), class = sd)
)

dist_prior <- brm(
  persistence ~ dist_z + (1 | Horizon),
  data         = sites_dist,
  family       = lognormal(),
  prior        = priors_v1,
  sample_prior = "only",
  chains = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123
)

# checks
# pp_check(dist_prior, type = "dens_overlay", ndraws = 100) + scale_x_log10()
# pp_check(dist_prior, type = "stat", stat = "median", ndraws = 1000) + scale_x_log10()
# pp_check(dist_prior, type = "stat", stat = "max",    ndraws = 1000) + scale_x_log10()

dist_blm <- brm(
  persistence ~ dist_z + (1 | Horizon),
  data    = sites_dist,
  family  = lognormal(),
  prior   = c(
    prior(normal(6, 2),      class = Intercept),  
    prior(normal(0, 1),      class = b),           
    prior(exponential(0.5),  class = sigma),
    prior(exponential(0.5),  class = sd)           
  ),
  chains  = 4,
  iter    = 2000,
  warmup  = 1000,
  cores   = 4,
  seed    = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/dist_blm"
)

# pp_check(dist_blm, ndraws = 100) + scale_x_log10() 
# plot(dist_blm)                   
# conditional_effects(dist_blm)    
# tidybayes::spread_draws(dist_blm, b_dist_z)  # posterior of the key coefficient

# M2: allow distance slope to vary by Horizon 
dist_blm2 <- brm(
  persistence ~ dist_z + (1 + dist_z | Horizon),
  data    = sites_dist,
  family  = lognormal(),
  prior   = c(
    prior(normal(6, 2),      class = Intercept),  
    prior(normal(0, 1),      class = b),           
    prior(exponential(0.5),  class = sigma),
    prior(exponential(0.5),  class = sd)         
  ),
  chains  = 4,
  iter    = 2000,
  warmup  = 1000,
  cores   = 4,
  seed    = 123,
  control = list(adapt_delta = 0.99), # increased, some divergent transitions
  file    = "data/derived_data/BRM/dist_blm2"
)

# summary(dist_blm2) 
# pp_check(dist_blm2, ndraws = 100) + scale_x_log10()               
# plot(dist_blm2)                   
# conditional_effects(dist_blm2)    
# tidybayes::spread_draws(dist_blm2, b_dist_z)  # posterior of the key coefficient

# M3: Add size to M1
dist_blm3 <- brm(
  persistence ~ dist_z + log(Area) + (1 | Horizon),
  data    = sites_dist,
  family  = lognormal(),
  prior   = c(
    prior(normal(6, 2),      class = Intercept),  
    prior(normal(0, 1),      class = b),           
    prior(exponential(0.5),  class = sigma),
    prior(exponential(0.5),  class = sd)         
  ),
  chains  = 4,
  iter    = 2000,
  warmup  = 1000,
  cores   = 4,
  seed    = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/dist_blm3"
)
# summary(dist_blm3) 

# pp_check(dist_blm3, ndraws = 100) + scale_x_log10() 
# plot(dist_blm3)                   
# conditional_effects(dist_blm3)    
# tidybayes::spread_draws(dist_blm3, b_logArea)  
# tidybayes::spread_draws(dist_blm3, b_dist_z)  

dist_blm4 <- brm(
  persistence ~ dist_z * log(Area) + (1 | Horizon),
  data   = sites_dist,
  family = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma),
    prior(exponential(0.5), class = sd)
  ),
  chains = 4, iter = 2000, warmup = 1000,
  cores  = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file = "data/derived_data/BRM/dist_blm4"
)

# summary(dist_blm4) 

# pp_check(dist_blm4, ndraws = 100) + scale_x_log10() 
# plot(dist_blm4)                   
# conditional_effects(dist_blm4)    
# tidybayes::spread_draws(dist_blm4, b_logArea)  
# tidybayes::spread_draws(dist_blm4, b_dist_z)  

dist_blm5 <- brm(
  persistence ~ dist_z + log(Area) + (1 + dist_z | Horizon),
  data   = sites_dist,
  family = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma),
    prior(exponential(0.5), class = sd),
    prior(lkj(2),           class = cor)   # prior on intercept-slope correlation
  ),
  chains = 4, iter = 2000, warmup = 1000,
  cores  = 4, seed = 123,
  control = list(adapt_delta = 0.99),
  file   = "data/derived_data/BRM/dist_blm5"
)
# summary(dist_blm5) 

# pp_check(dist_blm5, ndraws = 100) + scale_x_log10() 
# plot(dist_blm5)                   
# conditional_effects(dist_blm5)    
# tidybayes::spread_draws(dist_blm5, b_logArea)  
# tidybayes::spread_draws(dist_blm5, b_dist_z)  

#### Figure SI 14 ----

# model 4
m4_1 <- dist_blm4 |>
  spread_draws(b_dist_z) |>
  ggplot(aes(x = b_dist_z)) +
  geom_density(fill = "#2166ac", alpha = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Effect of distance on log(persistence)", y = "Density") +
  theme_classic()

m4_2 <- dist_blm4 |>
  spread_draws(b_logArea) |>
  ggplot(aes(x = b_logArea)) +
  geom_density(fill = "#2166ac", alpha = 0.6) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Effect of Area on log(persistence)", y = "Density") +
  theme_classic()

m4_plot <- (m4_1 | m4_2) + plot_annotation(tag_levels = "A")
ggsave(
  filename = file.path("figures", "Figure_SI14.tif"), plot = m4_plot,
  width = 10, height = 5, dpi = 300, device = tiff
)

#### Figure SI 15 ----

# Posterior of dist_z across models 
coef_df <- bind_rows(
  spread_draws(dist_blm,  b_dist_z) |> mutate(model = "M1"),
  spread_draws(dist_blm2, b_dist_z) |> mutate(model = "M2"),
  spread_draws(dist_blm3, b_dist_z) |> mutate(model = "M3"),
  spread_draws(dist_blm4, b_dist_z) |> mutate(model = "M4"),
  spread_draws(dist_blm5, b_dist_z) |> mutate(model = "M5")
)

p1 <- ggplot(coef_df, aes(x = b_dist_z, y = model, fill = model)) +
  stat_halfeye(
    .width      = c(0.89, 0.95),
    point_interval = mean_qi,
    normalize   = "panels"
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
  scale_fill_brewer(palette = "Set2", guide = "none") +
  labs(
    x = "Effect of distance on log(persistence)",
    y = NULL,
    title = "Distance effect across models"
  ) +
  theme_classic(base_size = 11) +
  theme(strip.background = element_blank())

ggsave(filename = file.path("figures", "Figure_SI15.tif"), plot = p1,
       height = 7, width = 7, dpi = 300, device = tiff)

#### Figure SI 16 ----

sites_dist$Size <- ifelse(
  sites_dist$Area < 2, "Hamlet",
  ifelse(
    sites_dist$Area >= 2 & sites_dist$Area < 5, "Small Village",
    ifelse(
      sites_dist$Area >= 5 & sites_dist$Area <= 20, "Large Village",
      ifelse(
        sites_dist$Area >= 20 & sites_dist$Area < 100, "Town",
        ifelse(
          sites_dist$Area >= 100, "City", NA)
      )
    )
  )
) 

# factorise
size_order <- c("Hamlet", "Small Village", "Large Village", "Town", "City")

sites_dist$Size <- factor(sites_dist$Size, 
                          levels = size_order, 
                          labels = size_order)

gg_dist_vio <- ggplot(sites_dist, aes(x = Size, y = dist, fill = Horizon, colour = Horizon)) +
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
    "Town"          = "Town", 
    "City" = "City"
  )) +
  
  scale_y_continuous(
    name   = "Distance from large sites (> 20 ha)",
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

ggsave(filename = file.path("figures", "Figure_SI16.tif"), plot = gg_dist_vio,
       width = 9, height = 10, dpi = 300, device = tiff)

#### Extra plots ----

## Distance by Horizon
# Summary plot of M4 
gg_dist_blm <- sites_dist |>
  group_by(Horizon) |>
  data_grid(
    dist_z = seq_range(dist_z, n = 50),
    Area   = median(Area)
  ) |>
  add_epred_draws(dist_blm4, ndraws = 200) |>
  ggplot(aes(x = dist_z, y = .epred, colour = Horizon, fill = Horizon)) +
  stat_lineribbon(aes(y = .epred), .width = 0.95, alpha = 0.2) +
  geom_point(
    data  = sites_dist,
    aes(x = dist_z, y = persistence),
    alpha = 0.3,
    size = 0.8,
    inherit.aes = FALSE,
    colour = "grey40"
  ) +
  facet_wrap(~ Horizon, ncol = 3, scales = "free_x") +
  scale_colour_manual(values = horizon_colours, guide = "none") +
  scale_fill_manual(values = horizon_colours, guide = "none") +
  scale_y_log10(labels = scales::label_number()) +
  labs(
    x = "Distance from city (SD units)",
    y = "Persistence (years)"
  ) +
  theme_classic(base_size = 11) +
  theme(
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    panel.spacing    = unit(0.6, "lines")
  )

# ggsave(
#   filename = file.path("figures", "SI_distance_blm.tif"), gg_dist_blm, 
#   width = 9, height = 10, dpi = 300, device = tiff
# )


## Interaction plot: distance effect at different Area quantiles

# use the median area by site class. 
# merging all sites above 20 as over 100 ha there are only 2 entries

area_quantiles <- sites_dist |>
  st_drop_geometry() |>
  mutate(size_class = cut(Area,
                          breaks = c(0, 2, 5, 20, Inf),
                          labels = c("Hamlets", "Small Villages", "Large Villages", "Towns/Cities"),
                          right  = TRUE
  )) |>
  group_by(size_class) |>
  summarise(
    area_rep = median(Area, na.rm = TRUE),
    n        = n()
  )

interaction_grid <- expand_grid(
  dist_z  = seq_range(sites_dist$dist_z, n = 50),
  Area    = area_quantiles$area_rep,
  Horizon = levels(as.factor(sites_dist$Horizon))[1]
) |>
  left_join(
    area_quantiles |> dplyr::select(area_rep, size_class),
    by = c("Area" = "area_rep")
  ) |>
  mutate(area_label = factor(size_class, 
                             levels = c("Hamlets", "Small Villages", 
                                        "Large Villages", "Towns/Cities")))

gg_dist_size <- interaction_grid |>
  add_epred_draws(dist_blm4, ndraws = 200, re_formula = NA) |>
  ggplot(aes(x = dist_z, y = .epred,
             colour = area_label, fill = area_label)) +
  stat_lineribbon(.width = 0.95, alpha = 0.15) +
  scale_colour_brewer(palette = "Dark2", name = "Site area (group median)") +
  scale_fill_brewer(palette = "Dark2", name = "Site area (group median)") +
  scale_y_log10(labels = scales::label_number()) +
  labs(
    x     = "Distance from city (SD units)",
    y     = "Persistence (years)",
    title = "Distance by size class"
  ) +
  theme_classic(base_size = 11) +
  theme(legend.position = "bottom") +
  facet_wrap(~ area_label)

# ggsave(
#   filename = file.path("figures", "SI_distance_blm_by_size2.tif"), plot = gg_dist_size, 
#   width = 7, height = 7, dpi = 300, device = tiff
# )