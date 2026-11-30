### This script reproduces the results presented in section 3.B in the paper and 2.5 in the SI -----
# In particular, sub-section "Settlement Size and Environment"
# results are stored locally and plotted via the Figure_6.R script. 

# Here you can find all information about the models, including prior and posterior predictive checks

# set up
install.packages("cmdstanr")
library(dagitty)
library(ggdag)
library(cmdstanr) 
library(bayesplot)
library(ggplot2)
library(dplyr)
library(patchwork)

install_cmdstan()
set_cmdstan_path()

## check model structure

dag <- dagitty("dag {
  GEO      -> Area
  GEO      -> Survival
  Area     -> Survival
}")

# Check identification
adjustmentSets(dag, exposure = "Area",  outcome = "Survival")
# { GEO }

adjustmentSets(dag, exposure = "GEO",   outcome = "Survival")
# {}

# Area: control for GEO → causally identified
# GEO: no adjustment needed → causally identified

# # Testable independencies
impliedConditionalIndependencies(dag)
# 
# # Visualise (better done in Figure_SI17.R script)
# ggdag(dag) +
#   theme_dag() 

# GEO → Area: geology determines agricultural productivity → determines how large a settlement can grow
# GEO → Survival: geology directly affects survival independently of size (some terrains are just more or less habitable long-term)
# Area → Survival: size provides resilience buffer regardless of geology

iter_all <- readRDS(file.path(targetdir, "rds", "iter_all.RDS"))
# pnum_master <- readRDS(file.path(targetdir, "rds", "sites_dist.RDS"))
# iter_all <- pnum_master |>
#   group_by(id, iteration) |>
#   reframe(
#     Area = max(Area, na.rm = TRUE),
#     longevity = first(persistence),
#     Geo  = first(GEO),
#     start = max(start.x, na.rm = TRUE)
#   )
# saveRDS(file.path(targetdir, "rds", "iter_all.RDS"))

mod_final <- cmdstan_model("scripts/aft_final.stan", force_recompile = TRUE)

scale2    <- function(x) (x - mean(x, na.rm=TRUE)) / sd(x, na.rm=TRUE)

iter_all <- iter_all |>
  mutate(Geo = ifelse(is.na(Geo), NA_character_, Geo))

make_stan_data_iter <- function(df) {
  geo_levels <- sort(unique(df$Geo))  # Geo not Geo
  list(
    N     = nrow(df),
    K_geo = length(geo_levels),
    y     = df$longevity,
    Area  = scale2(df$Area),
    geo   = as.integer(factor(df$Geo, levels = geo_levels))
  )
}

set.seed(1234)
N_ITER        <- 2
sampled_iters <- sort(sample(1:max(iter_all$iteration), N_ITER))

LOG_MED       <- 5.35
all_draws     <- list()
all_yrep      <- list()
all_yobs      <- list()

for (iter in sampled_iters) {
  cat("Fitting iteration", iter, "\n")
  
  df_iter <- iter_all |>
    ungroup() |>
    filter(
      iteration == iter,
      !is.na(longevity), !is.na(Geo),
      !is.na(Area), longevity > 0, is.finite(Area)
    )
  
  if (nrow(df_iter) < 20) next
  
  geo_levels <- sort(unique(df_iter$Geo))
  
  fit <- mod_final$sample(
    data            = make_stan_data_iter(df_iter),
    chains          = 4,
    parallel_chains = 4,
    iter_warmup     = 500,
    iter_sampling   = 1000,
    seed            = iter,
    refresh         = 0,
    max_treedepth   = 13,
    adapt_delta     = 0.95,
    init            = function() list(
      alpha     = LOG_MED,
      sigma     = as.numeric(best_c["sigma"]),
      Q         = as.numeric(best_c["Q"]),
      beta_area = 0.3,
      beta_geo  = rep(0, length(geo_levels))
    )
  )
  
  diag <- fit$diagnostic_summary()
  if (sum(diag$num_divergent) > 0) {
    cat("  Skipping — divergences\n")
    next
  }
  
  # Store y_rep and y_obs
  y_rep_iter   <- fit$draws("y_rep", format = "matrix")
  sampled_rows <- sample(nrow(y_rep_iter), 5)
  all_yrep[[as.character(iter)]] <- y_rep_iter[sampled_rows, ]
  all_yobs[[as.character(iter)]] <- df_iter$longevity
  
  # Store draws — AF_geo now = exp(alpha + beta_geo) from generated quantities
  af_geo_names <- paste0("AF_geo[", seq_along(geo_levels), "]")
  
  draws <- fit$draws(
    variables = c("AF_area", af_geo_names),
    format    = "df"
  ) |>
    rename_with(
      ~ geo_levels[as.integer(gsub("AF_geo\\[|\\]", "", .x))],
      starts_with("AF_geo")
    ) |>
    mutate(mc_iteration = iter)
  
  all_draws[[iter]] <- draws
  
  # Checkpoint
  saveRDS(list(draws = all_draws, yrep = all_yrep, yobs = all_yobs),
          "loop_checkpoint.RDS")
}

all_draws_df <- bind_rows(all_draws)
cat("\nCompleted:", length(all_draws), "of", N_ITER, "iterations\n")

saveRDS(all_draws_df, file.path(targetdir, "rds",  "all_draws_df.RDS"))
saveRDS(all_yrep, file.path(targetdir, "rds", "all_yrep.RDS"))
saveRDS(all_yobs, file.path(targetdir, "rds", "all_yobs.RDS"))