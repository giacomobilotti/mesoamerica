#### Persistence ----
# `terminus` is a year BP closing the study window (same meaning as in sample_dates()).

#' Persistence per site and Monte Carlo iteration
#'
#' Only sites starting before (older than) `terminus` are kept. Persistence is
#' the time from sampled start to sampled end, or to `terminus` if the last
#' phase ends there. It is at least 1 year, and `norm_pers` is computed after
#' that adjustment so both columns stay consistent.
#'
#' @param sites Output of [run_mc()] (needs `id, iteration, year, start, end`).
#' @param terminus Year BP closing the study window. Required.
#' @return Data frame with `id, iteration, available_pers, persistence,
#'   norm_pers, start, end` (`start`/`end` are sampled years BP).
mc_persistence <- function(sites, terminus = 431) {
  
  tmp <- sites[sites$start > terminus,]
  
  tmp <- tmp |>
    dplyr::group_by(id, iteration) |>
    dplyr::reframe(
      available_pers = max(year, na.rm = TRUE) - terminus,
      persistence    = ifelse(
        min(end, na.rm = TRUE) == terminus, available_pers,
        max(year, na.rm = TRUE) - min(year, na.rm = TRUE)),
      norm_pers      =  persistence / available_pers,
      start          = max(year, na.rm = TRUE),
      end            = ifelse(
        norm_pers == 1, terminus, min(year, na.rm = TRUE))
    ) 
  # force persistence to be at least 1 year
  tmp$persistence[tmp$persistence == 0] <- 1
  return(tmp)
  
}

#' Summarise persistence by site
#'
#' Works on any data frame with `id, persistence, norm_pers, start, end`, so it
#' also serves the resampled (survival) persistence.
#'
#' @inheritParams mc_persistence
#' @return One row per site: distribution of `persistence`, of `norm_pers`
persistence <- function(sites, terminus = 431) {
  
  tmp <- mc_persistence(sites, terminus = terminus) |>
    dplyr::group_by(id) |>
    dplyr::summarise(
      mean   = mean(persistence, na.rm = TRUE),
      median = median(persistence, na.rm = TRUE),
      q025   = quantile(persistence, 0.025, na.rm = TRUE),
      q975   = quantile(persistence, 0.975, na.rm = TRUE),
      q25    = quantile(persistence, 0.25, na.rm = TRUE),
      q75    = quantile(persistence, 0.75, na.rm = TRUE),
      # normalised
      mean_n   = mean(norm_pers, na.rm = TRUE),
      median_n = median(norm_pers, na.rm = TRUE),
      q025_n   = quantile(norm_pers, 0.025, na.rm = TRUE),
      q975_n   = quantile(norm_pers, 0.975, na.rm = TRUE),
      q25_n    = quantile(norm_pers, 0.25, na.rm = TRUE),
      q75_n    = quantile(norm_pers, 0.75, na.rm = TRUE),
      # years (for plotting)
      start = median(start, na.rm = TRUE),
      end   = median(end, na.rm = TRUE),
      .groups = "drop"
    )
  
  return(tmp)
}