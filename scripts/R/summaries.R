#### Summaries of Monte Carlo output ----
#' Summarise MC sim results by site
#' 
#' @param sites Output of [run_mc()].
#' @return One-row data frame: mean, median, q025, q975, q25, q75, iqr.
#'   All statistics ignore `NA`.

summary_site <- function(sites) {
  
  tmp <- sites |>
    dplyr::group_by(id, start, end) |>
    dplyr::summarise(
      median     = median(growth_cagr),
      mean       = mean(growth_cagr),
      q025       = quantile(growth_cagr, 0.025, na.rm = TRUE),   
      q975       = quantile(growth_cagr, 0.975, na.rm = TRUE),   
      q25        = quantile(growth_cagr, 0.25, na.rm = TRUE),    
      q75        = quantile(growth_cagr, 0.75, na.rm = TRUE),    
      iqr        = IQR(growth_cagr, na.rm = TRUE), # Interquartile range
      # Linear growth
      med_lin    = median(growth_linear),
      q025_lin   = quantile(growth_linear, 0.025, na.rm = TRUE),
      q975_lin   = quantile(growth_linear, 0.975, na.rm = TRUE),
      # Year
      med_year   = median(bcad_to_bp(year, bc_to_bp = FALSE)),
      q025_year  = quantile(year, 0.025),
      q975_year  = quantile(year, 0.975),
      area       = max(area, na.rm = TRUE) # the val is repeated but sometimes 0.1 or 0 is given (start/end) take the MAX val
    )
  return(tmp)
  
}


#' Summarise growth by period
#'
#' @param sites Output of [run_mc()].
#' @return One-row data frame: mean, median, q025, q975, q25, q75, iqr.

summary_period <- function(sites) {
  
  tmp <- sites |>
    dplyr::group_by(start, end) |>
    dplyr::summarise(
      median     = median(growth_cagr, na.rm = TRUE), # na.rm necessary as summary is not by site
      mean       = mean(growth_cagr, na.rm = TRUE), # na.rm necessary as summary is not by site
      q025       = quantile(growth_cagr, 0.025, na.rm = TRUE),   
      q975       = quantile(growth_cagr, 0.975, na.rm = TRUE),   
      q25        = quantile(growth_cagr, 0.25, na.rm = TRUE),    
      q75        = quantile(growth_cagr, 0.75, na.rm = TRUE),    
      iqr        = IQR(growth_cagr, na.rm = TRUE), # Interquartile range
      # Linear growth
      med_lin    = median(growth_linear, na.rm = TRUE),
      q025_lin   = quantile(growth_linear, 0.025, na.rm = TRUE),
      q975_lin   = quantile(growth_linear, 0.975, na.rm = TRUE),
      # Year
      med_year   = median(bcad_to_bp(year, bc_to_bp = FALSE)),
      q025_year  = quantile(year, 0.025),
      q975_year  = quantile(year, 0.975),
      area       = sum(area) # overall area by period 
    )
  
  return(tmp)
  
}