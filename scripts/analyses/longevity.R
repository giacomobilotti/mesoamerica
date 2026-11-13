#### Longevity  ----
## Use framework from https://www.pnas.org/doi/10.1073/pnas.2218834120

# load functions
for (f in list.files(file.path("scripts", "R"), full.names = TRUE, pattern = "\\.R$")) source(f)

# Load required packages
library(tidyverse)
library(survival)
library(flexsurv)  # This package handles multiple parametric survival models
library(MASS)      # For fitdistr

# # load MC sim results (or run the script)
targetdir <- file.path("data", "derived_data")

# all_sites_mc <- readRDS(file.path("iter_all.rds"))

sites <- read.csv(file.path(targetdir, "csv",  "sites_processed.csv"))
sites <- sites[,-1]

# set a seed if you want
set.seed(1234)
pnum_clean <- run_mc(sites = sites)
# saveRDS(pnum_clean, file.path(targetdir, "rds", "mc_sites_trajectories.RDS"))

# calculate persistence 
mc_pers <- mc_persistence(pnum_clean)

## Q: do large sites have longer lifespans?
# extract large sites IDs
large_sites <- sites$Sitio[sites$Area >= 10 & sites$start <= 510]

ex_large <- unique(sites$Sitio[sites$Area >= 10])
ex_large <- setdiff(ex_large, large_sites)

## add size information
mc_pers$size[mc_pers$id %in% large_sites] <- "Large"
mc_pers$size[mc_pers$id %in% ex_large] <- "Failed Large"
mc_pers$size[is.na(mc_pers$size)] <- "Small"

## add survival information 
mc_pers$survival <- ifelse(
  mc_pers$norm_pers == 1, 0, 1
  # 0 = alive, 1 = dead
)

## Plot persistence (or longevity)
gg_long <- ggplot(mc_pers[mc_pers$norm_pers < 1,], aes(x = persistence)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 40, fill = "grey70", colour = "white") +
  theme_minimal() +
  labs(
    x = "Persistence (years)",
    y = "Density",
    title = "Site persistence"
  )
# ggsave(filename = "site_persistence_MC.tiff", gg_long, dpi = 1200, width = 7, height = 7, units = "in")

## Extra plots
# # Facet by size category
# ggplot(mc_pers, aes(x = persistence, fill = size)) +
#   geom_histogram(
#     bins = 40,
#     position = "identity",
#     alpha = 0.5,
#     colour = "white"
#   ) +
#   theme_minimal() +
#   labs(
#     x = "Persistence (years)",
#     y = "Density",
#     title = "Site persistence by size class"
#   ) +
#   geom_density(alpha = 0.3, adjust = 1.2, aes(color = size)) +
#   facet_wrap(~size, scales = "free_y")
# ggplot(mc_pers, aes(x = persistence, colour = size, fill = size)) +
#   geom_density(alpha = 0.3, adjust = 1.2) +
#   theme_minimal()
# visually, it seems that the best fitting function could be a saturating one (try the density plots)
# this aligns with the results of pnas.2218834120
# However, we can also perform the same tests they did to find the best fitting function

# check for the best fitting function for each iteration

# in 997 out of 1000 cases the best distribution is the generalised gamma dist.
# This makes sense as many distribution used for survival analysis (e.g., Gamma, exp, Weibull)
# are special cases of this one

clus <- parallel::makeCluster(4, "FORK")
best_f <- parallel::parLapply(
  cl = clus,
  X = 1:max(mc_pers$iteration),
  fun = function(i) {
    times <- mc_pers$persistence[mc_pers$iteration == i]
    results <- compare_functions(times)
    return(results)
  }
)
parallel::stopCluster(clus)

bests <- c()
second <- c()
for(i in seq_along(best_f)) {
  bests <- c(bests, best_f[[i]]$Model[1])
  second <- c(second, best_f[[i]]$Model[2])
}
table(bests)
table(second)

clus <- parallel::makeCluster(4, "FORK")
gengammas <- parallel::parLapply(
  cl = clus,
  X = 1:max(mc_pers$iteration),
  fun = function(i) {
    
    times <- mc_pers$persistence[mc_pers$iteration == i]
    survivals <- mc_pers$survival[mc_pers$iteration == i]
    
    results <- fit_functions(times, survivals, set_func = "gengamma")
    
    return(results)
  }
)
parallel::stopCluster(clus)
saveRDS(gengammas, file.path(targetdir, "rds", "gengammas.RDS"))

### If you want to plot the gengammas uncomment here

# gengammas <- readRDS(file.path(targetdir, "gengammas.RDS"))
# 
# # extract gengamma values
# mus <-  c()
# sigmas <- c()
# Qs <- c()
# 
# for(i in 1:max(mc_pers$iteration)) {
#   coefs <- gengammas[[i]]$gengamma$res[,"est"]
#   
#   mus <- c(mus, coefs[1])
#   sigmas <- c(sigmas, coefs[2])
#   Qs <- c(Qs, coefs[3])
# }
# 
# coefs <- data.frame(
#   mu = mus,
#   sigma = sigmas,
#   Q = Qs
# )
# 
# best_c <- colMeans(coefs)
# 
# # # check it
# hist(rgengamma(
#   n = 1000,
#   mu = best_c[1],
#   sigma = best_c[2],
#   Q = best_c[2]
# ))
# # for(i in sample(1:1000, 10)){
# #   hist(rgengamma(
# #     n = 100,
# #     mu = coefs$mu[i],
# #     sigma = coefs$sigma[i],
# #     Q = coefs$Q[i]
# #   ), breaks = seq(0, 8000, 200))
# # }
# 
# ggplot(mc_pers[mc_pers$iteration == 123,], aes(x = persistence)) +
#   geom_histogram(
#     bins = 40,
#     alpha = 0.4,
#     position = "identity",
#     show.legend = FALSE
#   ) +
#   theme_minimal() 
# 
# ## Gengamma density plot
# # calculate density of the gengamma function
# gg_dens <- dgengamma(
#   1:max(mc_pers$persistence),
#   mu = best_c[1],
#   sigma = best_c[2],
#   Q = best_c[3]
# )
# 
# gg_df <- data.frame(
#   persistence = 1:max(mc_pers$persistence),
#   density = gg_dens
# )
# 
# ## Plot the mean function and the data 
# ggplot(mc_pers, aes(x = persistence) ) +
#   geom_histogram(
#     aes(y = after_stat(density)),
#     bins = 40,
#     alpha = 0.35,
#     position = "identity"
#   ) +
#   theme_minimal()

## find sites still occupied
# sites still occupied at the last phase
still_alive <- unique(mc_pers$id[mc_pers$survival == 0 & !is.na(mc_pers$survival)])
still_alive <- still_alive[!is.na(still_alive)]

mc_alive <- mc_pers[mc_pers$id %in% still_alive, ]

mc_alive$new_persistence <- sample_remaining(mc_alive$persistence, mu = best_c[1], sigma = best_c[2],
                 Q = best_c[3])

new_pers <- mc_pers
 
new_pers$persistence[new_pers$id %in% still_alive]  <- sample_remaining(
  new_pers$persistence[new_pers$id %in% still_alive],
  mu = best_c[1], sigma = best_c[2], Q = best_c[3]
  )
write.csv(new_pers, file.path(targetdir, "new_pers.csv"))

# summarise 
new_summ <- long_persistence(new_pers)

# plot persistence over time

# hist(new_summ$mean)

# ggplot(new_summ) +
#   geom_point(aes(x = bcad_to_bp(start, bc_to_bp = FALSE), y = mean)) +
#   geom_errorbar(
#     aes(
#       x = bcad_to_bp(start, bc_to_bp = FALSE),
#       ymin = q025,
#       ymax = q975    ),
#     width = 0,
#     alpha = 0.4
#   ) 
# 
# ggplot(new_summ) +
#   geom_point(aes(x = bcad_to_bp(start, bc_to_bp = FALSE), y = mean_n)) +
#   geom_errorbar(
#     aes(
#       x = bcad_to_bp(start, bc_to_bp = FALSE),
#       ymin = q025_n,
#       ymax = q975_n
#     ),
#     width = 0,
#     alpha = 0.4
#   )
# 
# 
# new_summ$size[new_summ$id %in% large_sites] <- "Large"
# new_summ$size[new_summ$id %in% ex_large] <- "Failed Large"
# 
# new_summ$size[is.na(new_summ$size)] <- "Small"
# 
# ## plot 
# ggplot(new_summ) +
#   geom_point(aes(x = bcad_to_bp(start, bc_to_bp = FALSE), y = mean, colour = size), 
#              alpha = 0.6) +
#   geom_smooth(aes(x = bcad_to_bp(start, bc_to_bp = FALSE), y = mean, color = size, fill = size),
#               method = "lm", se = TRUE) +
#   # facet_wrap(~ size) +
#   theme_minimal()
# 
# #### Time - persistence correlation ----
# # one would expect a decreasing correlation with time, however, given the resampling of end dates this should have been accounted for
# 
# 
# # Add transformed x as a new column
# new_summ <- new_summ |>
#   mutate(start_bp = bcad_to_bp(start, bc_to_bp = FALSE))
# 
# cor_results <- new_summ |>
#   group_by(size) |>
#   summarise(
#     cor_value = cor(start_bp, mean, use = "complete.obs"),
#     p_value = cor.test(start_bp, mean)$p.value,
#     .groups = "drop"
#   ) |>
#   mutate(
#     label = paste0("r = ", round(cor_value, 2), 
#                    ", p = ", signif(p_value, 3))
#   )
# 
# # Step 3: Plot
# sizes <- unique(new_summ$size)
# cols <- c("red3", "skyblue3", "green4")
# names(cols) <- sizes
# 
# xlim <- range(new_summ$start_bp, na.rm = TRUE)
# ylim <- range(new_summ$mean, na.rm = TRUE)
# 
# plot(NA, NA, xlim = xlim, ylim = ylim, 
#      xlab = "Years BC/AD", ylab = "Persistence", 
#      main = "")
# 
# for (s in sizes) {
#   dat <- new_summ[new_summ$size == s, ]
#   
#   # Points
#   points(dat$start_bp, dat$mean, col = cols[s], pch = 16, cex = 0.7)
#   
#   # Linear regression
#   fit <- lm(mean ~ start_bp, data = dat)
#   abline(fit, col = cols[s], lwd = 2)
#   
#   # Correlation
#   cor_res <- cor.test(dat$start_bp, dat$mean)
#   r_val <- round(cor_res$estimate, 2)
#   p_val <- signif(cor_res$p.value, 3)
#   
#   # Annotate in plot (adjust positions to avoid overlap)
#   x_pos <- max(dat$start_bp) * 0.5
#   y_pos <- 3400 * (0.9 - 0.1*which(sizes == s))
#   text(x_pos, y_pos, labels = paste0("r=", r_val, ", p=", p_val), 
#        col = cols[s], adj = 0)
# }
# 
# # Add legend
# legend("topright", legend = sizes, col = cols, pch = 16, lwd = 2)
# 
# # summarise persistence by category
# new_summ |>
#   group_by(size) |>
#   summarise(
#     mean_persistence = mean(mean, na.rm = TRUE),
#     median_persistence = median(mean, na.rm = TRUE),
#     q975 = quantile(mean, probs = .975, na.rm = TRUE),
#     q025 = quantile(mean, probs = .025, na.rm = TRUE),
#     n = n()
#   )
# 
# ggplot(new_summ, 
#        aes(x = -start, y = mean,  color = size)) +
#   geom_point(alpha = 0.5) +
#   geom_smooth(method = "lm", se = TRUE, aes(fill = size)) +
#   ggpubr::stat_cor(method = "pearson") +
#   labs(
#     x = "Distance to nearest city ≥10ha (km)",
#     y = "Total site duration (years)"
#   ) +
#   theme_minimal() 
# 
# # kruskal.test(mean ~ size, data = new_summ)
# 
# ggplot(new_summ, aes(x = size, y = mean, fill = size)) +
#   geom_boxplot(alpha = 0.6) +
#   geom_jitter(width = 0.2, alpha = 0.4) +
#   ylab("Persistence") +
#   theme_minimal()