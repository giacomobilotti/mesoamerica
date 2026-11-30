### This script reproduces the results presented in section 3.A and 3.B in the paper and 2.2 in the SI -----


# Here you can find all information about the models, including prior and posterior predictive checks

# set up
library(brms)
library(tidybayes)
library(ggplot2)
library(dplyr)
library(patchwork)
library(modelr)

targetdir <- file.path("data", "derived_data")

# only the site_dist function is needed 
for (f in list.files(file.path("scripts", "R"), full.names = TRUE, pattern = "\\.R$")) source(f)

## Site preparation 
# if stored locally, load the site_dist rds 
sites_dist <- readRDS(file.path(targetdir, "rds", "sites_dist.RDS"))

# # load sites (if sites_dist.RDS is not stored locally)
# sf_sites <- st_read(dsn = file.path(targetdir, "yautepec.gpkg"),
#                     layer = "sites_processed") 
# 
# pnum_clean <- readRDS(file.path(targetdir, "rds", "mc_sites_trajectories.RDS"))
# ss <- pnum_clean[pnum_clean$iteration==1,]
# ss$start.y <- ss$start
# ss$start <- bcad_to_bp(ss$start.y, bc_to_bp = FALSE)
# # factorise by period
# ss$Horizon <- ifelse(
#   ss$start <= -500, "Formative Period",
#   ifelse(
#     ss$start >= -100 & ss$start <= 300, "Teotihuacan Period",
#     ifelse(
#       ss$start >= 450 & ss$start <= 850, "Post-Teotihuacan Period",
#       ifelse(
#         ss$start >= 1150 & ss$start <= 1300, "Aztec Growth Period",
#         ifelse(
#           ss$start == 1440, "Aztec Imperial Period", NA
#         )
#       )
#     )
#   )
# )
# 
# phase_order <- c("Formative Period", "Teotihuacan Period",
#                  "Post-Teotihuacan Period", "Aztec Growth Period",
#                  "Aztec Imperial Period")
# 
# ss$Horizon <- factor(ss$Horizon,
#                      levels = phase_order,
#                      labels = phase_order)
# 
# sites_dist <- left_join(
#   ss, sf_sites[,-4], by = join_by("id" == "Sitio", "start.y" == "start", "area" == "Area")
# ) |>
#   st_as_sf()
# 
# # calculate site distance
# sites_dist <- dist_func(sites_dist, size = 20)
# 
# # sites_sp$dist[sites_sp$dist == Inf] <- NA # in one period there was a Inf (a city was not close to a city as it was the only one > 20 ha)
# sites_dist <- sites_dist |>
#   mutate(dist_z = as.numeric(scale(as.numeric(dist))))
# # save
# saveRDS(sites_dist, file.path(targetdir, "rds", "sites_dist.RDS"))

sites_dist$geo <- ifelse(
  sites_dist$GEO == "Alluvium", "Alluvium", ifelse(
    sites_dist$GEO == "Conglomerate Foothills" | sites_dist$GEO == "Conglomerate-Sandstone Foothills",
    "Conglomerate Foothills", ifelse(
      sites_dist$GEO == "Basalt Foothills", "Basalt Foothills", "Hills-Mountains"
    )
  )
)

# sites_dist <- sites_dist |>
#   mutate(GEO = factor(GEO, levels = c(
#     "Alluvium",                        # reference (most productive)
#     "Conglomerate Foothills",
#     "Conglomerate-Sandstone Foothills",
#     "Basalt Foothills",
#     "Hills-Limestone",
#     "Mountains"                          
#   )))

sites_dist <- sites_dist |>
  mutate(geo = factor(geo, levels = c(
    "Alluvium",                        # reference (most productive)
    "Conglomerate Foothills",
    "Basalt Foothills",
    "Hills-Mountains"
    )))


# # Check n per geology type
# sites_dist |> 
#   st_drop_geometry() |>
#   count(GEO) |> 
#   arrange(n)

# Store n_phases distribution per geology
sites_dist |>
  st_drop_geometry() |>
  group_by(geo) |> # group_by(GEO) |>
  summarise(
    n        = n(),
    mean_ph  = mean(n_phases_total, na.rm = TRUE),
    median_ph = median(n_phases_total, na.rm = TRUE),
    sd_ph    = sd(n_phases_total, na.rm = TRUE),
    mean_y  = mean(persistence, na.rm = TRUE),
    median_y = median(persistence, na.rm = TRUE),
    sd_y    = sd(persistence, na.rm = TRUE)
  ) |>
  arrange(desc(mean_ph)) |>
  write.csv(
    file.path(targetdir, "csv", "Table_SI6.csv")
  )

# Recode as ordered factor
sites_dist <- sites_dist |>
  mutate(n_phases_ord = ordered(n_phases_total))  # ordered factor 1 < 2 < 3 < 4 < 5

#### GEO BRM ----

##### GEO vs phase longevity ----

## prior checks 
m_geo_prior <- brm(
  n_phases_ord ~ geo, #GEO,
  data = sites_dist,
  family = cumulative("logit"),
  prior = c(
    prior(normal(0, 1.5), class = Intercept),
    prior(normal(0, 1), class = b)
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)
# pp_check(m_geo_prior)

## fit model 
m_geo <- brm(
  n_phases_ord ~ geo, #GEO
  data   = sites_dist,
  family = cumulative("logit"),   # proportional odds model
  prior  = c(
    prior(normal(0, 1.5), class = Intercept),  # threshold intercepts
    prior(normal(0, 1),   class = b)           # no sigma/shape needed
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_geo_simplified"
)

# # sanity checks
# pp_check(m_geo, ndraws = 100, stats = "")
# plot(m_geo)
# geo_sum <- summary(m_geo)
# View(geo_sum$fixed)

# plot results 
gg_geo <- m_geo |>
  gather_draws(`b_geo.*`, regex = TRUE) |> # change to b_GEO if needed
  ggplot(aes(x = .value, y = reorder(.variable, .value))) +
  stat_halfeye() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Effect relative to Alluvium (log-odds)", y = NULL) +
  theme_minimal()

ggsave(gg_geo, filename = file.path("figures", "Figure_SI9.tif"), 
       width = 9, height = 7, device = tiff, dpi = 300)

# write.csv(geo_sum$fixed[-c(1:4),], file = file.path(targetdir, "csv", "SI.2.2_geo_phase_simplified.csv"))

##### GEO vs longevity ----

## prior checks 
m_geo_prior <- brm(
  persistence ~ geo, #GEO,
  data   = sites_dist,
  family = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),  # log-scale, adjust if needed
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma)
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)
# log scale to see better
pp_check(m_geo_prior) +
  scale_x_log10()

## model
m_geo_pers <- brm(
  persistence ~ geo, #GEO,
  data   = sites_dist,
  family = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),  # log-scale, adjust if needed
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma)
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_geo_pers_simplified"
)

# Checks
# pp_check(m_geo_pers, ndraws = 100)
# summary(m_geo_pers)
# m_geo_pers <- add_criterion(m_geo_pers, "loo")

# Plot
gg_geo_pers <- m_geo_pers |>
  gather_draws(`b_geo.*`, regex = TRUE) |> # use b_GEO if needed
  ggplot(aes(x = .value, y = reorder(.variable, .value))) +
  stat_halfeye() +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Effect relative to Alluvium (log scale)", y = NULL)  +
  theme_minimal()

ggsave(gg_geo_pers, filename = file.path("figures", "Figure_SI10.tif"), 
       width = 9, height = 7, device = tiff, dpi = 300)

### Distance from rivers BRM ----

# same procedure as for GEO
m_riv_prior <- brm(
  n_phase_ord ~ river_s,
  data   = sites_dist,
  family  = cumulative("logit"),
  prior  = c(
    prior(normal(0, 1.5), class = Intercept),  # threshold intercepts
    prior(normal(0, 1),   class = b)           # no sigma/shape needed
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)

# pp_check(m_riv_prior, ndraws = 100) +
#   scale_x_log10()

m_riv <- brm(
  n_phases_ord ~ river_s,
  data    = sites_dist,
  family  = cumulative("logit"),
  prior  = c(
    prior(normal(0, 1.5), class = Intercept),  # threshold intercepts
    prior(normal(0, 1),   class = b)           # no sigma/shape needed
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_riv"
)

# Checks
# pp_check(m_riv, ndraws = 100)
# summary(m_riv)
m_riv <- add_criterion(m_riv, "loo")

## Rivers but with persistence in years 
m_riv_prior <- brm(
  persistence ~ river_s,
  data   = sites_dist,
  family = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),  # log-scale, adjust if needed
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma)
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)
# pp_check(m_riv_prior, ndraws = 100) +
#   scale_x_log10()

m_riv_pers <- brm(
  persistence ~ river_s,
  data    = sites_dist,
  family  = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),  
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma)
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_riv_pers"
)

# Checks
# mostly fine but some it overestimates a bit small persistence
# pp_check(m_riv_pers, ndraws = 100) + scale_x_log10() 
# summary(m_riv_pers)
m_riv_pers <- add_criterion(m_riv_pers, "loo")

## Interaction (check if it varies by horizon)
m_riv_pers_horizon <- brm(
  persistence ~ river_s * Horizon,
  data    = sites_dist,
  family  = lognormal(),
  prior   = c(
    prior(normal(6, 1.5),   class = Intercept),
    prior(normal(0, 1),     class = b),           # covers main effects and interactions
    prior(exponential(0.5), class = sigma)
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_riv_pers_horizon"
)

# checks
# pp_check(m_riv_pers_horizon, ndraws = 100) + scale_x_log10()
# summary(m_riv_pers_horizon)
m_riv_pers_horizon <- add_criterion(m_riv_pers_horizon, "loo")

# Compare to the model without interaction — is the interaction earning its complexity?

loo_compare(m_riv_pers, m_riv_pers_horizon)

## plot rivers
newdat <- tibble(
  river_s = seq(
    min(sites_dist$river_s, na.rm = TRUE),
    max(sites_dist$river_s, na.rm = TRUE),
    length.out = 100
  )
)

pred_pers <- epred_draws(
  m_riv_pers,
  newdata = newdat
) |>
  group_by(river_s) |>
  summarise(
    median = median(.epred),
    lower = quantile(.epred, 0.025),
    upper = quantile(.epred, 0.975)
  )

# gg_riv_pers <- ggplot(pred_pers,
#              aes(river_s, median)) +
#   geom_ribbon(aes(ymin = lower, ymax = upper),
#               alpha = 0.2, fill = "#2c7fb8") +
#   geom_line(linewidth = 1, col = "#2c7fb8") +
#   labs(
#     x = "Distance to river (scaled)",
#     y = "Predicted persistence (years)"
#   ) +
#   theme_minimal()
# 
# ggsave(gg_riv_pers, filename = file.path("figures", "SI_riv_pers.tif"), 
#        width = 10, height = 5, device = tiff, dpi = 300)

# plot phases
nd_riv <- tibble(
  river_s = seq(min(sites_dist$river_s, na.rm = TRUE),
                max(sites_dist$river_s, na.rm = TRUE),
                length.out = 100)
)
# Predicted probabilities per phase category
preds_riv <- m_riv |>
  epred_draws(newdata = nd_riv) |>
  group_by(river_s, .category) |>
  summarise(
    median = median(.epred),
    lower  = quantile(.epred, 0.025),
    upper  = quantile(.epred, 0.975),
    .groups = "drop"
  ) |>
  mutate(phase_label = paste("Phase", .category))

# # plot
# gg_riv <- ggplot(preds_riv, aes(x = river_s, y = median)) +
#   geom_ribbon(aes(ymin = lower, ymax = upper),
#               fill = "#2c7fb8", alpha = 0.2) +
#   geom_line(color = "#2c7fb8", linewidth = 0.9) +
#   facet_wrap(~ phase_label, nrow = 2) +
#   scale_y_continuous(labels = scales::percent_format(accuracy = 1),
#                      limits = c(0, NA)) +
#   labs(
#     x        = "Distance to river (scaled)",
#     y        = "Predicted probability",
#   ) +
#   theme_minimal(base_size = 12) +
#   theme(
#     strip.text       = element_text(face = "bold", size = 11),
#     panel.grid.minor = element_blank(),
#     plot.title       = element_text(face = "bold"),
#     plot.subtitle    = element_text(color = "gray40")
#   )
# 
# ggsave(gg_riv, filename = file.path("figures", "SI_riv_phase.tif"), 
#        width = 10, height = 6, device = tiff, dpi = 300)

## posterior plots 
gg_riv_draw1 <- m_riv |>
  spread_draws(b_river_s) |>
  ggplot(aes(x = b_river_s)) +
  stat_halfeye(
    fill = "#2c7fb8", alpha = 0.8,
    point_interval = median_qi, .width = c(0.89, 0.95)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x        = "Effect of river distance on phase count (log-odds)",
    y        = NULL
    ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y      = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold"),
    plot.subtitle    = element_text(color = "gray40")
  )

gg_riv_draw2 <- m_riv_pers |>
  spread_draws(b_river_s) |>
  ggplot(aes(x = b_river_s)) +
  stat_halfeye(
    fill = "#2c7fb8", alpha = 0.8,
    point_interval = median_qi, .width = c(0.89, 0.95)
  ) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  labs(
    x        = "Effect of river distance on persistence (log-odds)",
    y        = NULL
    ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.y      = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title       = element_text(face = "bold"),
    plot.subtitle    = element_text(color = "gray40")
  )

gg_comb <- gg_riv_draw1 + gg_riv_draw2

ggsave(gg_comb, filename = file.path("figures", "Figure_SI11.tif"), 
       width = 10, height = 5, device = tiff, dpi = 300)

### GEO & Rivers ----

# prior checks
m_geo_riv_prior <- brm(
  n_phases_ord ~ geo + river_s,
  data = sites_dist,
  family = cumulative("logit"),
  prior  = c(
    prior(normal(0, 1.5), class = Intercept),  
    prior(normal(0, 1),   class = b)  
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)
# log scale to see better
# pp_check(m_geo_riv_prior) +
#   scale_x_log10()

m_geo_riv <- brm(
  n_phases_ord ~ geo + river_s,
  data = sites_dist,
  family = cumulative("logit"),
  prior  = c(
    prior(normal(0, 1.5), class = Intercept),  
    prior(normal(0, 1),   class = b)           
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_geo_riv_simplified"
)

## LOO checks
m_geo      <- add_criterion(m_geo, "loo")
m_riv      <- add_criterion(m_riv, "loo")
m_geo_riv  <- add_criterion(m_geo_riv, "loo")

# GEO and GEO/RIV are equivalent. Only river is not good
loo_compare(
  m_geo$criteria$loo,
  m_riv$criteria$loo,
  m_geo_riv$criteria$loo
)

#### Rivers and max Area ----
sites_dist_m <- sites_dist |>
  group_by(iteration, id) |>
  reframe(persistence = max(persistence),
          Area = max(Area),
          river_s = mean(river_s))

m_riv_a_pers <- brm(
  persistence ~ river_s + log(Area),
  data    = sites_dist_m,
  family  = lognormal(),
  prior  = c(
    prior(normal(6, 2),     class = Intercept),  
    prior(normal(0, 1),     class = b),
    prior(exponential(0.5), class = sigma)
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/BRM/m_riv_area_pers"
)

m   <- m_riv_a_pers           
dat <- sites_dist_m            
col_main <- "brown4"

gg_pp <- pp_check(m, ndraws = 100) +
  scale_x_log10() +
  labs(x = "Persistence (log scale)", y = "Density") +
  theme_minimal()

d <- as_draws_df(m)

eff <- tibble(
  `River distance (+1 SD)` = exp(d$b_river_s),
  `Area doubled`           = 2^d$b_logArea
) |>
  pivot_longer(everything(), names_to = "effect", values_to = "ratio")

eff_sum <- eff |>
  group_by(effect) |>
  summarise(med = median(ratio),
            lo  = quantile(ratio, .025),
            hi  = quantile(ratio, .975),
            p_gt1 = mean(ratio > 1),            # posterior probability of an increase
            .groups = "drop")
print(eff_sum)

# Area absorbes all the variation in persistence
# gg_eff <- ggplot(eff, aes(x = ratio)) +
#   geom_density(fill = col_main, color = NA, alpha = .4) +
#   geom_vline(xintercept = 1, lty = 2) +
#   geom_vline(data = eff_sum, aes(xintercept = med), color = col_main, linewidth = .8) +
#   geom_vline(data = eff_sum, aes(xintercept = lo),  color = col_main, lty = 3) +
#   geom_vline(data = eff_sum, aes(xintercept = hi),  color = col_main, lty = 3) +
#   facet_wrap(~ effect, ncol = 1, scales = "free_y") +
#   scale_x_log10() +
#   labs(x = "Ratio of median persistence (log scale; solid = median, dotted = 95% CrI)",
#        y = "Posterior density") +
#   theme_minimal() +
#   theme(axis.text.y = element_blank(), panel.grid.minor = element_blank())
# 
# ggsave("figures/persistence_effects.tiff", gg_eff, width = 8, height = 5, units = "in", dpi = 300)
# 
## Extra plots: trend line of predicted persistence vs rivers and areas (separate)
# curve_df <- function(nd) {
#   mu   <- posterior_linpred(m, newdata = nd)     # log scale (identity link) -> exp = median
#   yrep <- posterior_predict(m, newdata = nd)     # simulated persistence of individual sites
#   nd |> mutate(
#     med = apply(exp(mu), 2, median),
#     lo  = apply(exp(mu), 2, quantile, .025),
#     hi  = apply(exp(mu), 2, quantile, .975),
#     plo = apply(yrep,    2, quantile, .025),
#     phi = apply(yrep,    2, quantile, .975)
#   )
# }
# 
# plot_curve <- function(cd, xvar, xlab, logx = FALSE) {
#   g <- ggplot(cd, aes(x = .data[[xvar]])) +
#     geom_point(data = dat, aes(y = persistence), color = "grey40", alpha = .5, size = 1.2) +
#     geom_ribbon(aes(ymin = plo, ymax = phi), fill = col_main, alpha = .10) +
#     geom_ribbon(aes(ymin = lo,  ymax = hi),  fill = col_main, alpha = .30) +
#     geom_line(aes(y = med), color = col_main, linewidth = 1) +
#     scale_y_log10() +
#     labs(x = xlab, y = "Persistence (log scale)") +
#     theme_minimal()
#   if (logx) g <- g + scale_x_log10()
#   g
# }
# 
# # river_s varies, Area at its median
# nd_river <- tibble(river_s = seq(min(dat$river_s, na.rm = TRUE),
#                                  max(dat$river_s, na.rm = TRUE), length.out = 100),
#                    Area    = median(dat$Area, na.rm = TRUE))
# 
# # Area varies (log-spaced), river_s at its mean
# nd_area <- tibble(Area    = exp(seq(log(min(dat$Area, na.rm = TRUE)),
#                                     log(max(dat$Area, na.rm = TRUE)), length.out = 100)),
#                   river_s = mean(dat$river_s, na.rm = TRUE))
# 
# gg_river <- plot_curve(curve_df(nd_river), "river_s", "Distance to river (standardised)")
# gg_area  <- plot_curve(curve_df(nd_area),  "Area",    "Area (log scale)", logx = TRUE)
# 
# ggsave("figures/persistence_river.tiff", gg_river, width = 8, height = 5, units = "in", dpi = 300)
# ggsave("figures/persistence_area.tiff",  gg_area,  width = 8, height = 5, units = "in", dpi = 300)
