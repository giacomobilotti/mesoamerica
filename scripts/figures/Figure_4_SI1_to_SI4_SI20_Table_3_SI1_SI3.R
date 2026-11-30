#### Figures 4 & SI1-4; 20 ----
# This code is translated by original python code made by I. Romanowska. 
# The authors used Claude (Anthropic) to assist with translating analysis code from Python to R.
# All code was checked by the authors.

library(tidyverse)   # dplyr, tidyr, ggplot2, readr, purrr, stringr
library(readxl)
library(scales)
library(patchwork)   # for stacking plots (replaces plt.subplots)

theme_set(theme_minimal(base_size = 12))

# sites/chrono paths
sites_file  <- file.path(targetdir, "csv", "sites_processed.csv")
chrono_file <- file.path(sourcedir, "YVSurvey-Chronology.xlsx")

# Palette
colors <- c("#B8391F", "#2D9B98", "#E6B43F", "#1E4D52", "#D97636", 
            "#7952B3", "#3D2817", "#8C9440", "#E8A598") 

# Simple stand-in for seaborn's regplot: jittered points + OLS line with 95% CI.
# As in seaborn, the jitter only moves the points; the fit uses the raw data.
regplot <- function(data, x, y, x_jitter = 0, pt_col = colors[3],
                    line_col = colors[5], lw = 1) {
  ggplot(data, aes(.data[[x]], .data[[y]])) +
    geom_jitter(width = x_jitter, height = 0, colour = pt_col, alpha = 0.6) +
    geom_smooth(method = "lm", formula = y ~ x, level = 0.95,
                colour = line_col, linewidth = lw)
}

## Load and reshape the site data
raw <- read_csv(sites_file, show_col_types = FALSE) |>
  dplyr::select(-any_of(c("...1", "Unnamed: 0")))        # drop the index column

# Site x phase table of area (pivot_table with aggfunc = 'sum')
wide <- raw |>
  group_by(Sitio, start) |>
  summarise(Area = sum(Area, na.rm = TRUE), .groups = "drop") |>
  pivot_wider(names_from = start, values_from = Area)

# Python: reverse the columns, then move Sitio to the front.
phase_cols <- setdiff(names(wide), "Sitio")
phase_cols <- phase_cols[order(as.numeric(phase_cols), decreasing = TRUE)]
wide <- wide[, c("Sitio", phase_cols)]

## Chronology
chrono <- read_excel(chrono_file, skip = 2) |>
  slice(-1) |>                                    # chrono.iloc[1:]
  mutate(Start = as.numeric(Start), End = as.numeric(End))

phases_all <- rev(chrono$Phase)                   # oldest -> youngest
order_all  <- c("Site", phases_all)

# Name the columns by position (df.columns = order)
names(wide) <- order_all

# Drop the colonial phases (last two in the reversed list)
phases <- head(phases_all, -2)

df <- wide |>
  dplyr::select(all_of(c("Site", phases))) |>
  dplyr::select(where(~ !all(is.na(.x))))                # dropna(axis = 1, how = 'all')

phases <- intersect(phases, names(df))            # in case a phase column vanished

df <- df |>
  filter(if_any(all_of(phases), ~ !is.na(.x)))    # dropna(subset = phases, how = 'all')

## Site-level parameters
# Apogee, Pop_max, Not_before, Not_after, Persistence, Apogee_start/end,
# Rate, Apogee_duration

M <- as.matrix(df[, phases])
n <- nrow(M)

start_of <- setNames(chrono$Start, chrono$Phase)
end_of   <- setNames(chrono$End,   chrono$Phase)

Pop_max <- apply(M, 1, function(r) if (all(is.na(r))) NA_real_ else max(r, na.rm = TRUE))

first_idx <- apply(M, 1, function(r) { i <- which(!is.na(r)); if (length(i)) i[1] else NA_integer_ })
last_idx  <- apply(M, 1, function(r) { i <- which(!is.na(r)); if (length(i)) i[length(i)] else NA_integer_ })

# Phases in which the site reaches its maximum size (can be several)
apogee_idx <- lapply(seq_len(n), function(i) which(M[i, ] == Pop_max[i]))
Apogee <- map_chr(apogee_idx, ~ if (length(.x)) paste(phases[.x], collapse = ", ") else NA_character_)

Not_before   <- unname(start_of[phases[first_idx]])
Not_after    <- unname(end_of[phases[last_idx]])
Apogee_start <- unname(start_of[phases[map_int(apogee_idx, ~ if (length(.x)) .x[1] else NA_integer_)]])
Apogee_end   <- unname(end_of[phases[map_int(apogee_idx, ~ if (length(.x)) .x[length(.x)] else NA_integer_)]])

first_value <- M[cbind(seq_len(n), first_idx)]
td <- Apogee_start - Not_before

# Rate = (log(max size) - log(first size)) / years from start to apogee start
Rate <- case_when(
  Pop_max == first_value                                                  ~ 1,
  is.na(Pop_max) | Pop_max <= 0 | is.na(first_value) | first_value <= 0   ~ NA_real_,
  is.na(td) | td == 0                                                     ~ NA_real_,
  TRUE ~ (log(Pop_max) - log(first_value)) / td
)

df <- df |>
  mutate(Apogee = Apogee,
         Pop_max = Pop_max,
         Not_before = Not_before,
         Not_after = Not_after,
         Persistence = Not_after - Not_before,
         Apogee_start = Apogee_start,
         Apogee_end = Apogee_end,
         Rate = Rate,
         Apogee_duration = Apogee_end - Apogee_start)

# # 4. Size distribution
# max(df$Pop_max, na.rm = TRUE)
# df |> filter(Pop_max > 100) |> t()
# df |> filter(Pop_max > 30) |> 
#   dplyr::select(Site, Pop_max)
# 
# ggplot(df, aes(Pop_max)) +
#   geom_histogram(bins = 30, fill = colors[1]) +
#   scale_x_log10()

# # Keep sites that start before the end of the study period (1520)
# cat(nrow(df), "\n")
# df <- df |> filter(Not_before < 1520)
# cat(nrow(df), "\n")

# ---- Per-phase summaries ----------------------------------------------------
df_periods <- df[, phases]

col_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

total_population <- colSums(df_periods, na.rm = TRUE)
largest_site     <- map_dbl(df_periods, col_max)
mean_size        <- colMeans(df_periods, na.rm = TRUE)
prop_largest_site <- largest_site / total_population * 100

# Area in sites > 20 ha
urban_sites <- map_dbl(df_periods, ~ sum(.x[.x > 20], na.rm = TRUE))
urban_sites
largest_site / urban_sites * 100

# ID of the largest site in each phase
largest_site_ids <- purrr::map(phases, ~ df$Site[which(df[[.x]] == largest_site[[.x]])]) |>
  set_names(phases)
largest_site_ids

# Sanity check on one phase
# df |> 
#   dplyr::select(EF, Site) |> 
#   drop_na()

df_topsite <- tibble(
  Phase = phases,
  `Total Area, Ha` = total_population,
  `Mean Size, Ha` = mean_size,
  `Largest Site, Ha` = largest_site,
  `Proportion Largest Site, %` = prop_largest_site
)
# df_topsite
# write.csv(df_topsite, file.path(targetdir, "csv", "Table_SI3.csv"))

# mean(colMeans(df[, phases], na.rm = TRUE))

# ---- Largest site vs mean size / total area 
## This has not been included in the SI
ph_df <- tibble(Phase = factor(phases, levels = phases),
                Largest = largest_site, Mean = mean_size,
                Total = total_population, Prop = prop_largest_site)
# 
# ggplot(ph_df, aes(Phase, group = 1)) +
#   geom_line(aes(y = Largest, colour = "Largest site")) +
#   geom_line(aes(y = Mean,    colour = "Mean size")) +
#   labs(colour = NULL, y = NULL)
# 
# ggplot(ph_df, aes(Phase, group = 1)) +
#   geom_line(aes(y = Largest, colour = "Largest site")) +
#   geom_line(aes(y = Total,   colour = "Total occupied area")) +
#   labs(colour = NULL, y = NULL)
# # Two stacked panels (plt.subplots(2, 1))
# p_top <- ggplot(ph_df, aes(Phase, Prop, group = 1)) +
#   geom_line(colour = colors[1]) +
#   scale_y_continuous(labels = label_percent(scale = 1)) +
#   labs(x = NULL, y = NULL,
#        title = "Proportion of population living in the largest site")
# 
# p_bottom <- ggplot(ph_df, aes(Phase, group = 1)) +
#   geom_line(aes(y = Largest, colour = "Largest site")) +
#   geom_line(aes(y = Total,   colour = "Total occupied area")) +
#   scale_colour_manual(values = c("Largest site" = colors[4],
#                                  "Total occupied area" = colors[2])) +
#   labs(x = NULL, y = NULL, colour = NULL)
# 
# p_top / p_bottom

# ---- Size categories 
size_breaks <- c(0, 2, 5, 20, 100, 200)
df <- df |> mutate(Size_cat = cut(Pop_max, breaks = size_breaks))   # right-closed, like pd.cut

size_category_counts <- df |>
  count(Size_cat, name = "count") |>
  mutate(percent = count / sum(count) * 100)
# size_category_counts
write.csv(size_category_counts, file.path(targetdir, "csv", "Table_SI1.csv"))

# ggplot(size_category_counts, aes(Size_cat, count, fill = Size_cat)) +
#   geom_col(show.legend = FALSE) +
#   scale_fill_manual(values = colors[1:5]) +
#   labs(title = "Distribution of Sites by Size Category",
#        x = "Size Category", y = "Number of Sites") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# 
# ---- Size category x phase (using the site's area in each phase) ------------
df_melted <- df |>
  dplyr::select(Site, all_of(phases)) |>
  pivot_longer(-Site, names_to = "Phase", values_to = "Value", values_drop_na = TRUE) |>
  mutate(Size_cat = cut(Value, breaks = size_breaks),
         Phase = factor(Phase, levels = phases))

contingency_table <- table(Size_cat = df_melted$Size_cat, Phase = df_melted$Phase)
ct <- as.data.frame.matrix(contingency_table)      # rows = size classes, cols = phases

df_ct <- bind_rows(ct, Large = colSums(ct[-1, ])) |>   # "Large" = everything above 2 ha
  rownames_to_column("Size_cat")
# df_ct

### Fig SI 2 ----
# Lollipop plot: small (<2 ha) and large (>2 ha) sites per phase
lolly <- tibble(Phase = factor(phases, levels = phases),
                small = as.numeric(ct[1, ]),
                large = as.numeric(colSums(ct[-1, ])))

gg_si2 <- ggplot(lolly, aes(Phase)) +
  geom_segment(aes(xend = Phase, y = 0, yend = small, colour = "small sites <2"), alpha = 0.7) +
  geom_segment(aes(xend = Phase, y = small, yend = small + large, colour = "large sites >2"), alpha = 0.7) +
  geom_point(aes(y = small, colour = "small sites <2"), size = 2.5) +
  geom_point(aes(y = small + large, colour = "large sites >2"), size = 2.5) +
  scale_colour_manual(values = c("small sites <2" = colors[1], "large sites >2" = colors[4])) +
  labs(y = "Count sites", colour = NULL) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path("figures", "Figure_SI2.tiff"), gg_si2, width = 9, height = 5, dpi = 300
)

# Totals, urban counts and % large per phase
total_urban_sites_per_phase <- colSums(ct[4:5, ])      # 20-100 and 100-200 ha
total_sites_per_phase       <- colSums(ct)
percentage_large_per_phase  <- colSums(ct[-1, ]) / total_sites_per_phase * 100

df_ct_prop <- bind_rows(
  df_ct,
  tibble(Size_cat = "Total",         !!!as.list(total_sites_per_phase)),
  tibble(Size_cat = "Percent_Large", !!!as.list(percentage_large_per_phase))
)

### Table 3 ----
# df_ct_prop
# we added median in the paper
write.csv(df_ct_prop, file.path(targetdir, "csv", "Table_3a.csv"))

# 5. Persistence
# ggplot(df, aes(Persistence)) + geom_histogram(bins = 50, fill = colors[3])

# # ECDF (all sites)
# ggplot(df, aes(Persistence)) +
#   stat_ecdf(geom = "point", colour = colors[3]) +
#   labs(title = "ECDF Persistence", y = NULL)

# Phase lengths
chrono <- chrono |> 
  mutate(length = 1+ End - Start)
chrono$length[chrono$length >= 600] <- 600

gg_si1 <- ggplot(chrono, aes(length)) +
  geom_histogram(breaks = seq(0, 600, by = 100), fill = "steelblue", col = "white")

ggsave(
  filename = file.path("figures", "Figure_SI1.tiff"), gg_si1, width = 7, height = 5, dpi = 300
)

# ---- Persistence relative to the time available to the site -----------------
max_time <- 1520
df <- df |>
  mutate(Time_available = max_time - Not_before,
         Potential = Persistence / Time_available)

gg_si3 <- ggplot(df, aes(Potential)) + 
  geom_histogram(bins = 20, fill = colors[3], col = "white") +
  ylab("Count")

ggsave(
  filename = file.path("figures", "Figure_SI3.tiff"), gg_si3, width = 7, height = 5, dpi = 300
)

data_filtered <- df |> filter(is.finite(Potential))

gg_si4 <- regplot(data_filtered, "Not_before", "Potential", x_jitter = 100) +
  coord_cartesian(ylim = c(0, 1.1)) +
  xlab("Not before year")

ggsave(
  filename = file.path("figures", "Figure_SI4.tiff"), gg_si4, width = 7, height = 5, dpi = 300
)

## Figure 4 ----

# df_end: only sites whose lifespan was NOT truncated by the end of the study
# period (Potential != 1). In pandas NaN != 1 is TRUE, so NAs are kept.
df_end <- df |> filter(is.na(Potential) | Potential != 1)
nrow(df_end)
# df_end |>
#   filter(is.finite(Potential)) |>
#   regplot("Not_before", "Potential", x_jitter = 100) +
#   coord_cartesian(ylim = c(0, 1.1))

hamlets <- df_end |> filter(Pop_max <= 2)
large   <- df_end |> filter(Pop_max > 2)
urban   <- df_end |> filter(Pop_max > 20)

pers_groups <- bind_rows(
  tibble(group = "Total Persistence",               Persistence = df_end$Persistence),
  tibble(group = "Persistence of hamlets, < 2 ha",  Persistence = hamlets$Persistence),
  tibble(group = "Persistence of larger sites, >2 ha", Persistence = large$Persistence),
  tibble(group = "Persistence of urban sites, > 20 ha", Persistence = urban$Persistence)
) |>
  drop_na(Persistence) |>
  mutate(group = factor(group, levels = unique(group)))

group_cols <- c("Total Persistence" = colors[3],
                "Persistence of hamlets, < 2 ha" = colors[4],
                "Persistence of larger sites, >2 ha" = colors[5],
                "Persistence of urban sites, > 20 ha" = colors[7])

mean_persistence <- mean(df_end$Persistence, na.rm = TRUE)

gg_4 <- ggplot(pers_groups, aes(Persistence, colour = group)) +
  stat_ecdf(data = filter(pers_groups, group != "Total Persistence"),
            geom = "line", alpha = 0.6) +
  stat_ecdf(data = filter(pers_groups, group != "Total Persistence"),
            geom = "point", alpha = 0.6) +
  stat_ecdf(data = filter(pers_groups, group == "Total Persistence"),
            geom = "step", linewidth = 1) +
  geom_vline(xintercept = mean_persistence, colour = "grey50", linetype = "dashed") +
  scale_colour_manual(values = group_cols) +
  scale_y_continuous(labels = label_percent()) +
  labs(x = "Persistence (years)", y = NULL, colour = NULL,
       caption = sprintf("Dashed line: mean persistence = %.2f", mean_persistence)) +
  theme(legend.position = "inside",
        legend.position.inside = c(0.98, 0.04),
        legend.justification = c(1, 0),
        legend.background = element_rect(fill = "white", colour = "grey80"))

ggsave(
  filename = file.path("figures", "Figure_4.tiff"), gg_4, width = 9, height = 5, dpi = 300
)

# ECDF summary table (quantiles use R's default type 7 = pandas' linear interpolation)
probs <- c(0.10, 0.25, 0.50, 0.75, 1.00)
q <- function(x) unname(quantile(x, probs, na.rm = TRUE))
ecdf_table <- tibble(
  `ECDF Percentile`       = c("10%", "25%", "50%", "75%", "100%"),
  Total                   = q(df_end$Persistence),
  `Hamlets (< 2 ha)`      = q(hamlets$Persistence),
  `Larger Sites (> 2 ha)` = q(large$Persistence),
  `Urban Sites (> 20 ha)` = q(urban$Persistence)
)

# ecdf_table
# write.csv(ecdf_table, file.path(targetdir, "csv", "Table_SI4.csv"))

# Sites present in EC, MC and LC that rose in the Early Classic and then declined
df_classic <- df |> filter(!is.na(EC), !is.na(MC), !is.na(LC))

df_classic_rise <- df_classic |>
  filter(EC > TF * 2) |>   # sites with NA in TF drop out, as in pandas
  filter(LC < MC) |>
  filter(MC > 10)

# nrow(df_classic_rise)

# Long format, ordered by phase
df_melted_line <- df_classic_rise |>
  dplyr::select(Site, all_of(phases)) |>
  pivot_longer(-Site, names_to = "Phase", values_to = "Value",
               values_drop_na = TRUE) |>
  mutate(Phase = factor(Phase, levels = phases)) |>
  arrange(Site, Phase)

# Last point of each line, used for the site labels
last_points <- df_melted_line |>
  group_by(Site) |>
  slice_tail(n = 1) |>
  ungroup()

gg_si20 <- ggplot(df_melted_line, aes(Phase, Value, group = Site)) +
  geom_line(alpha = 0.5) +
  ggrepel::geom_text_repel(data = last_points, aes(label = Site), size = 3, hjust = 0, direction = "y", nudge_x = 0.15) +
  scale_x_discrete(drop = FALSE) +
  labs(title = "Value Trajectories Across Phases for Classic Period Sites",
       x = "Phase", y = "Value") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

ggsave(
  filename = file.path("figures", "Figure_SI20.tiff"), gg_si20, width = 9, height = 5, dpi = 300
)

# # ---- Persistence vs size and start date -------------------------------------
# # TODO (from notebook): add regression values to the plot
# regplot(df_end, "Persistence", "Pop_max")
# 
# df_end <- df_end |> mutate(SizeToPers = Pop_max / Persistence)
# df_end_big <- df_end |> filter(Pop_max > 20)
# df_big     <- df     |> filter(Pop_max > 20)
# 
# regplot(df,       "Not_before", "Persistence", x_jitter = 100)
# regplot(df_end,   "Not_before", "Persistence", x_jitter = 100)
# regplot(df_big,   "Not_before", "Persistence", x_jitter = 100)
# regplot(df_end,   "Not_before", "Persistence", x_jitter = 50)
# 
# mean(df_end$Persistence, na.rm = TRUE)
# 
# # Linear regression helper (replaces scipy.stats.linregress)
# linreg <- function(data, x, y) {
#   d <- data |> select(all_of(c(x, y))) |> drop_na()
#   if (nrow(d) == 0) {
#     message("Not enough data to perform regression after dropping NaNs.")
#     return(invisible(NULL))
#   }
#   fit <- lm(reformulate(x, y), data = d)
#   cf  <- summary(fit)$coefficients
#   out <- list(slope = cf[2, 1], intercept = cf[1, 1],
#               r_value = cor(d[[x]], d[[y]]),
#               p_value = cf[2, 4], std_err = cf[2, 2])
#   cat(sprintf("Slope of the regression line (%s vs %s): %s\n", y, x, out$slope))
#   cat("Intercept:", out$intercept, "\n")
#   cat("R-value:", out$r_value, "\n")
#   cat("P-value:", out$p_value, "\n")
#   cat("Standard error:", out$std_err, "\n")
#   invisible(out)
# }
# 
# linreg(df_end, "Not_before", "Persistence")
# 
# # Survival curve (1 - ECDF)
# surv <- df |> drop_na(Persistence) |>
#   arrange(Persistence) |>
#   mutate(survival = 1 - row_number() / n())
# 
# ggplot(surv, aes(Persistence, survival)) +
#   geom_point() +
#   labs(title = "Survival Curve of Persistence", y = NULL)
# 
# # =============================================================================
# # 6. Apogees
# # =============================================================================
# apogee_counts <- df |>
#   separate_rows(Apogee, sep = ",\\s*") |>
#   count(Apogee, name = "Count") |>
#   rename(Phase = Apogee)
# apogee_counts
# 
# tibble(Phase = phases) |>
#   left_join(apogee_counts, by = "Phase") |>
#   replace_na(list(Count = 0)) |>
#   mutate(Phase = factor(Phase, levels = phases)) |>
#   ggplot(aes(Phase, Count)) +
#   geom_col(fill = colors[1]) +
#   labs(title = "Frequency of the apogees falling into the phase") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# 
# # =============================================================================
# # 7. Rate of change
# #    (log(Pop_max) - log(first size)) / years from start to apogee start
# # =============================================================================
# regplot(filter(df, Rate != 1), "Rate", "Pop_max")
# 
# ggplot(filter(df, Rate != 1), aes(Not_before, Rate)) + geom_point()
# 
# # ---- Classic-period risers --------------------------------------------------
# df_classic <- df |> filter(!is.na(EC), !is.na(MC), !is.na(LC))
# 
# df_classic_rise <- df_classic |>
#   filter(EC > TF * 2) |>        # NA in TF drops the row, as in pandas
#   filter(LC < MC) |>
#   filter(MC > 10)
# nrow(df_classic_rise)
# 
# traj <- df_classic_rise |>
#   select(Site, all_of(phases)) |>
#   pivot_longer(-Site, names_to = "Phase", values_to = "Value", values_drop_na = TRUE) |>
#   mutate(Phase = factor(Phase, levels = phases)) |>
#   arrange(Site, Phase)
# 
# traj_labels <- traj |> group_by(Site) |> slice_tail(n = 1) |> ungroup()
# 
# ggplot(traj, aes(Phase, Value, group = Site)) +
#   geom_line(alpha = 0.5) +
#   geom_text(data = traj_labels, aes(label = Site), hjust = 0, size = 3) +
#   scale_x_discrete(drop = FALSE) +
#   labs(title = "Value Trajectories Across Phases for Classic Period Sites") +
#   theme(axis.text.x = element_text(angle = 45, hjust = 1))
# 
# # "Ridgeplot": one small panel per site
# ggplot(traj, aes(Phase, Value, group = Site)) +
#   geom_line(alpha = 0.8) +
#   facet_grid(rows = vars(Site), scales = "free_y") +
#   scale_x_discrete(drop = FALSE) +
#   labs(title = "Ridgeplot of Values per Phase for Each Site", y = NULL) +
#   theme(strip.text = element_blank(),
#         axis.text.x = element_text(angle = 45, hjust = 1))
# 
# # =============================================================================
# # 8. Potential vs Not_before: diagnostics and regression
# # =============================================================================
# summary(df$Not_before);  unique(df$Not_before);  sum(is.na(df$Not_before))
# summary(df$Potential);   unique(df$Potential);   sum(is.na(df$Potential))
# 
# # Exclude infinite, NA and Potential == 1
# regression_data_filtered <- df |> filter(is.finite(Potential), Potential != 1)
# 
# regplot(regression_data_filtered, "Not_before", "Potential",
#         x_jitter = 100, line_col = "red", lw = 2) +
#   coord_cartesian(ylim = c(0, 1.1)) +
#   labs(title = "Regression Plot of Potential vs. Not_before (Filtered)",
#        x = "Not_before (Start Date)",
#        y = "Potential (Persistence / Time_available)")
# 
# linreg(regression_data_filtered, "Not_before", "Potential")
