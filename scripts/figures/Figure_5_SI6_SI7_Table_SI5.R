### Persistence vs Area ----
# Settlement size sections in the paper and SI
# load data from spatial figures script

library(brms)
library(tidybayes)
library(ggplot2)
library(dplyr)
library(patchwork)
library(modelr)


# base model

# use phase number instead of persistence
targetdir <- file.path("data", "derived_data")

sites_dist <- readRDS(file.path(targetdir, "rds", "sites_dist.RDS"))

sites_dist <- sites_dist |>
  mutate(n_phases_ord = ordered(n_phases_total))  # ordered factor 1 < 2 < 3 < 4 < 5

### Phases by area ----

phases <- sites_dist |>
  group_by(id, persistence, n_phases_ord, survival) |>
  reframe(
    MaxArea = max(Area)
  ) 

phases <- phases |>
  mutate(
    
    area = scale(log(MaxArea))[,1],
    # comment if you do not want to add 1 phases to right-censored data
    phases = ifelse(survival == 0, as.numeric(n_phases_ord) + 1, as.numeric(n_phases_ord)),
    phases = ordered(phases)
  )

## simple scatterplpot

# ct <- cor.test(as.numeric(phases$phases), phases$MaxArea, method = "pearson")
# 
# lab <- sprintf("r = %.2f [95%% CI: %.2f, %.2f]\np = %s\nn = %d",
#                ct$estimate, ct$conf.int[1], ct$conf.int[2],
#                format.pval(ct$p.value, digits = 2, eps = 0.001),
#                nrow(phases))
# 
# ggplot(phases, aes(y = as.numeric(phases), x = MaxArea)) +
#   geom_point() +
#   theme_minimal() +
#   labs(x = "Area [ha]", y = "N of Phases") +
#   geom_smooth(method = lm, level = 0, lty = 2, col = "black", lwd = .5) +
#   annotate("text", x = -Inf, y = Inf, label = lab,
#            hjust = -0.1, vjust = 1.2, size = 3.5)

#### Figure 5 ----

gg_scat <- ggplot(phases, aes(y = as.numeric(phases), x = MaxArea)) +
  geom_point() +
  # scale_x_log10() +
  theme_minimal() +
  labs(x = "Area [ha]", y = "N of Phases") +
  geom_smooth(method = lm, level = 0, lty = 2, col = "black", lwd = .5)

ggsave(gg_scat, filename = file.path("figures", "Figure_5.tiff"), units = "in", 
       width = 7, height = 6)

# cor.test(
#   as.numeric(phases$phases),
#   phases$area
# )

## prior checks
m_area_prior <- brm(
  phases ~ area,
  data    = phases,
  family  = cumulative("logit"),
  prior   = c(
    prior(normal(0, 1.5), class = Intercept),
    prior(normal(0, 1),   class = b)
  ),
  sample_prior = "only",
  chains = 4, iter = 2000
)

# pp_check(m_area_prior, ndraws = 100)

## model
m_area <- brm(
  phases ~ area,
  data    = phases,
  family  = cumulative("logit"),
  prior   = c(
    prior(normal(0, 1.5), class = Intercept),
    prior(normal(0, 1),   class = b)
  ),
  chains  = 4, iter = 2000, warmup = 1000, cores = 4, seed = 123,
  control = list(adapt_delta = 0.95),
  file    = "data/derived_data/m_phase_area"
)

# # Uncomment for diagnostics
# pp_check(m_area, ndraws = 100)
# summary(m_area)

# Coefficient
# m_area |>
#   spread_draws(b_area) |>
#   summarise(median = median(b_area),
#             lower  = quantile(b_area, 0.025),
#             upper  = quantile(b_area, 0.975))
# there is a small credible effect of max area over the number of phases
# median lower upper
# 0.373 0.220 0.522

### Figure SI 6 ----
# Coefficient posterior (the effect itself)
gg_area <- m_area |>
  spread_draws(b_area) |>
  ggplot(aes(x = b_area)) +
  stat_halfeye(fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "Effect of log(Area) on phase count (log-odds)", y = NULL) +
  theme_minimal()

ggsave(gg_area, filename = file.path("figures", "Figure_SI6.tif"), 
       width = 9, height = 7, device = tiff, dpi = 300)

# Divide by phase category
nd <- tibble(area = seq(min(phases$area, na.rm = TRUE),
                              max(phases$area, na.rm = TRUE),
                              length.out = 100))

preds <- m_area |>
  epred_draws(newdata = nd, value = ".epred")  # gives P(category) per draw

preds_summary <- preds |>
  group_by(area, .category) |>
  summarise(
    median = median(.epred),
    lower  = quantile(.epred, 0.055),
    upper  = quantile(.epred, 0.945),
    .groups = "drop"
  )

# ggplot(preds_summary, aes(x = area, y = median, color = .category, fill = .category)) +
#   geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
#   geom_line(linewidth = 1) +
#   labs(x = "log(MaxArea), standardized", y = "Predicted probability",
#        color = "N phases", fill = "N phases",
#        title = "Predicted phase category probabilities across site area") +
#   theme_minimal()

## Plot with raw area scale 
# Reconstruct actual area values from the z-scored log
area_mean <- mean(log(phases$MaxArea), na.rm = TRUE)
area_sd   <- sd(log(phases$MaxArea), na.rm = TRUE)

preds_summary <- preds_summary |>
  mutate(MaxArea_raw = exp(area * area_sd + area_mean))

# ggplot(preds_summary, aes(x = MaxArea_raw, y = median, color = .category, fill = .category)) +
#   geom_ribbon(aes(ymin = lower, ymax = upper), alpha = 0.15, color = NA) +
#   geom_line(linewidth = 1) +
#   scale_x_log10() +
#   labs(x = "MaxArea (ha, log scale)", y = "Predicted probability",
#        color = "N phases", fill = "N phases",
#        title = "Predicted phase category probabilities by site area") +
#   theme_minimal() +
#   facet_wrap(~ .category, nrow = 2)
  
### summary table creation ----
# Predicted probability per phase category at representative area values
# e.g. 10th, 50th, 90th percentile of area, plus min/max
area_vals <- c(-0.517, 0.941, 1.64, 2.46) 
# scaled from the real: c(0.3, 2.9, 8.6, 30.6) 
# you can use quantiles, but most sites are small
# quantile(phases$area, probs = c(0.1, 0.5, 0.9), na.rm = TRUE)

nd <- tibble(area = area_vals)

table_by_phase <- m_area |>
  epred_draws(newdata = nd, value = ".epred") |>
  group_by(area, .category) |>
  reframe(
    median = median(.epred),
    lower  = quantile(.epred, 0.055),
    upper  = quantile(.epred, 0.945)
  ) 

# Recreate area labels matching your settlement categories
area_labels <- c(
  "-0.517" = "Hamlets",
  "0.941"    = "Small\nVillages",
  "1.64"   = "Large\nVillages",
  "2.46"   = "Towns/\nCities"
)

table_by_phase <- table_by_phase |>
  mutate(
    area_label = factor(area_labels[as.character(area)],
                        levels = area_labels),
    phase_label = paste("Phase", .category)
  )
write.csv(table_by_phase[,-1], file.path(targetdir, "csv", "Table_SI5.csv"))

### Figure SI 7 ----
gg_phases <- ggplot(table_by_phase, aes(x = area_label, y = median, group = .category)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), 
              fill = "#2c7fb8", alpha = 0.2) +
  geom_line(color = "#2c7fb8", linewidth = 0.9) +
  geom_point(color = "#2c7fb8", size = 2) +
  facet_wrap(~ phase_label, nrow = 2) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     limits = c(0, NA)) +
  labs(
    x = NULL,
    y = "Predicted probability"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    strip.text = element_text(face = "bold", size = 11),
    axis.text.x = element_text(size = 9),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    plot.subtitle = element_text(color = "gray40")
  )

ggsave(gg_phases, filename = file.path("figures", "Figure_SI7.tif"), 
       width = 12, height = 7, device = tiff, dpi = 300)

## Look at relationship between persistence and phases 
# plot(as.numeric(phases$phases), phases$persistence)
# plot(phases$phases, phases$persistence)
# cor.test(as.numeric(phases$phases), phases$persistence)
# 0.6959989 