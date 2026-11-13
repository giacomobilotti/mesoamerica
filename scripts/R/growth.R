#### Growth rate functions and MC ---- 
# G = (P2 - P1) / (t2 - t1)
# we need to calculate the slope of the line connecting the two year estimates


#' Growth rates for all sites
#'
#' @param sampled_df Output of [sample_dates()] (needs `id`, `year`, `area`).
#' @return Same data with `growth_cagr` and `growth_linear` added.
growth_rate <- function(sampled_df) {
  
  required <- c("id", "year", "area")
  
  if (!all(required %in% colnames(sampled_df))) {
    stop("sampled_df columns must contain: id, year, area")
  }
  
  sampled_df$growth_cagr <- NA_real_
  sampled_df$growth_linear <- NA_real_
  
  for(id in unique(sampled_df$id)) {
    
    tsite <- sampled_df[sampled_df$id == id,]
    # make sure it is sorted (years BP)
    tsite <- tsite[order(tsite$year, decreasing = TRUE), ]
    
    prev_area <- c(NA, tsite$area[-nrow(tsite)])
    prev_year <- c(NA, tsite$year[-nrow(tsite)])
    
    year_diff <- pmax(1, prev_year - tsite$year) # make sure the min value is 1 year
    
    # sampled_df$prev_year[sampled_df$id == id] <- prev_year
    # sampled_df$year_diff[sampled_df$id == id] <- year_diff
    # sampled_df$prev_area[sampled_df$id == id] <- prev_area
    
    sampled_df$start[sampled_df$id == id]  <- tsite$start
    sampled_df$end[sampled_df$id == id]    <- tsite$end
    # CAGR: compound annual growth rate (percentage)
    growth_cagr <- (tsite$area / prev_area)^(1 / year_diff) - 1
    growth_cagr[is.infinite(growth_cagr)] <- NA
    sampled_df$growth_cagr[sampled_df$id == id] <- growth_cagr
    
    # Linear: simple annual growth rate (ha/year)
    growth_linear <- (tsite$area - prev_area) / year_diff
    growth_linear[is.infinite(growth_linear)] <- NA
    sampled_df$growth_linear[sampled_df$id == id] <- growth_linear
  }
  
  return(sampled_df)
}

## run examples 
# tmc1 <- run_mc(test[test$Sitio %in% c(160,200),], terminus = 510, iterations = 1000)
# tmc2 <- run_mc(test[test$Sitio %in% c(160,200),], terminus = 510, iterations = 1000,
#                start_method = 'exp', end_method = 'exp', peak_method = 'norm')