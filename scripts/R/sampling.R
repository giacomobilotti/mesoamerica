#### Rule-based sampling of calendar dates ----
# All dates are in years BP (larger = older), so within a phase start > end.
# Expected input: one row per site-phase with columns for site id, phase start,
# phase end (BP) and area (ha). Output years are BP and non-increasing.

##### helper functions for the sampling

#' Sample date using exponential sampling
#' 
#' @param start,end Phase limits in years BP (`start >= end`).
#' @param perc Exponential decay (`perc > 0`)
#' @return A single integer-valued number.
exp_sampling <- function(start, end, perc) {
  
  if (start - end < 0) stop("start - end is negative! Dates must be in years BP.")
  if (perc <= 0) stop("perc must be > 0")
  
  # phase length in years, always positive
  delta <- start - end
  
  # calculate lambda
  L <- 1 / (delta / perc) 
  
  for (i in 1:1000) {
    delay <- floor(rexp(1, rate = L))
    if (delay < delta) return(delay) # if <= is used, values that equal start/end could be sampled
  }
  stop("Failed to sample truncated exponential after 1000 attempts.\nIf 'perc' is very low, increase it; otherwise change seed / try again.")
}

#' Sample a peak year from a truncated normal
#'
#' Normal centred on the phase midpoint with `sd = peak_sd_perc * (start - end)`,
#' truncated to `[end, start]` (inverse CDF, no rejection loop), then floored.
#'
#' @param start,end Phase limits in years BP (`start >= end`).
#' @param peak_sd_perc SD as a proportion of phase length (>= 0). 0 returns the midpoint.
#' @return A single integer-valued number.
norm_peak <- function(start, end, peak_sd_perc) {
  
  if (start < end) stop("Start must be older than end (years BP).")
  if(peak_sd_perc < 0) stop("The peak_sd_perc you chose is invalid! It must be > 0.")
  if(peak_sd_perc > 1) warning("The peak_sd_perc you chose is > 1. This will make your sd bigger than the phase interval.")
  
  phase <- start - end 
  
  mean_peak <- start - phase / 2
  
  if (peak_sd_perc == 0) {
    warning("sd will be 0. All values equal the mean (no variation).")
    return(floor(mean_peak))
  }
  
  std <- phase*peak_sd_perc
  
  for(i in 1:1000){
    peak <- floor(rnorm(n = 1, mean = mean_peak, sd = std))
    if(peak <= start && peak >= end) return(peak)
  } 
  stop("Failed to sample truncated normal after 1000 attempts.\nIf 'sd' is large, decrease it; otherwise change seed / try again.")
  
}

check_sampled_dates <- function(df) {
  
  if (any(df$year <= 0)) warning("Non-positive years detected")
  
  by(df, df$id, function(x) {
    
    if (!isTRUE(all(diff(x$year) < 0))) {
      stop("Years are not strictly decreasing for site ", x$id[1])
    }
    
    if (any(x$area < 0)) {
      stop("Negative area detected for site ", x$id[1])
    }
  })
  
  invisible(TRUE)
}

#### Main function ----

#' Rule-based sampling of start, peak and end dates for each site
#'
#' @param sites Data frame with one row per site-phase (dates in years BP).
#' @param site_id_col,area_col,start_col,end_col Column names in `sites`.
#' @param start_method,end_method `"unif"` or `"exp"` (truncated exponential).
#' @param peak_method `"unif"` or `"norm"` (truncated normal).
#' @param peak_sd_perc SD of the normal peak as a proportion of phase length.
#' @param perc Decay of the truncated exponential (see [exp_sampling()]).
#' @param terminus Year BP that closes the study window. A site whose sampled
#'   end is older than `terminus` gets area 0 at its end (abandonment). Required.
#' @return Data frame with columns `id, start, end, year, area` (years BP).
sample_dates <- function(sites, site_id_col = "Sitio", area_col = "Area",
                         start_method = 'unif', end_method = 'unif', peak_method = 'unif',
                         peak_sd_perc = .1, perc = 5, terminus = 1) {
  
  # check for start/end mistakes. Start must happen before end
  invalid_dates <- sites[sites$start <= sites$end, ]
  if(nrow(invalid_dates) > 0) {
    stop(paste0('Error: start >= end. Are you using BC/AD years instead of BP?\n',
                'Sites affected: ', paste(unique(invalid_dates[[site_id_col]]), collapse = ', '), '\n'
    ))
  }
  # check for multiple measurement in the same phase 
  has_duplicates <- sapply(unique(sites[[site_id_col]]), function(site_id) {
    site_subset <- sites[sites[[site_id_col]] == site_id, ]
    nrow(site_subset) != length(unique(site_subset$start)) # getting a TRUE/FALSE
  })
  
  sites_with_duplicates <- unique(sites[[site_id_col]])[has_duplicates] # extract only TRUE rows
  
  if(length(sites_with_duplicates) > 0) {
    stop(paste0('Error: Duplicates found.\n',
                'Sites affected: ', paste(sites_with_duplicates, collapse = ', '), '\n'))
  }
  
  if (!start_method %in% c("unif", "exp")) stop("start_method must be 'unif' or 'exp'.")
  
  if (!end_method %in% c("unif", "exp")) stop("end_method must be 'unif' or 'exp'.")
  
  if (!peak_method %in% c("unif", "norm")) stop("peak_method must be 'unif' or 'norm'.")
  
  output <- list()
  
  for(id in unique(sites[[site_id_col]])) {
    tsite <- sites[sites[[site_id_col]] == id,]
    
    # step 1: sample start
    # cat(paste0('\nSampling site ', tsite[[site_id_col]][1]))
    
    if (start_method == "unif") {
      
      start_1 <- runif(1, min = tsite$end[1], max = tsite$start[1]) |> floor()
      
    } else if (start_method == "exp") {
      
      # define phase start/end
      a <- tsite$start[1]  # older BP
      b <- tsite$end[1]    # younger BP
      
      delay <- exp_sampling(a, b, perc = perc)
      
      start_1 <- a - delay
      
    } 
    
    # step 2&3: end and peaks 
    if(nrow(tsite) == 1) {
      
      # cat(paste0('\nThe site end during the same phase (single-phased).'))
      if(end_method == 'unif') {
        
        end_1 <- runif(1, min = tsite$end[1], max = start_1) |> floor()
        
        # cat('\nEnd year: \n', end_1, '\nIt was sampled between year ', start_1 + 1, ' and year ', tsite$end) 
      } else if (end_method == "exp") {
        
        delay <- exp_sampling(start_1, tsite$end[1], perc = perc)
        
        end_1 <- start_1 - delay
        
      }
      
      if(peak_method == 'unif') {
        peak_1 <- runif(
          n = 1,
          max = start_1,
          min = end_1
        ) |> floor() 
        
        peaks_all <- peak_1 # for consistency
        # cat(paste0('\nThe site is single-phased, only one peak is sampled and it is at year: \n'))
        # print(peak_1) 
        
      } else if(peak_method == 'norm') {
        
        peak_1 <- norm_peak(start = start_1, end = tsite$end[1], peak_sd_perc = peak_sd_perc)
          
        peaks_all <- peak_1 
        
      } 
      
      years_all <- c(start_1, peaks_all, end_1)
      
    } else {
      # sampling end for multi phase sites
      
      if(end_method == 'unif') {
        
        end_1 <- runif(
          n = 1, 
          max = tsite$start[nrow(tsite)], 
          min = tsite$end[nrow(tsite)]
        ) |> floor()
        
        # cat(paste0('Site ', tsite[[site_id_col]][1], ' has ', nrow(tsite), ' phases.'))
        # cat('\nSampling a the first and last peak.')
        
      } else if(end_method == 'exp') {
        
        a <- tsite$start[nrow(tsite)]
        b <- tsite$end[nrow(tsite)]
        
        delay <- exp_sampling(start = a, end = b, perc = perc)
        
        end_1 <- b + delay 
        
        # cat(paste0('Site ', tsite[[site_id_col]][1], ' has ', nrow(tsite), ' phases.'))
        # cat('\nSampling a the first and last peak.')
      } else stop("end_method must be 'unif' or 'exp'.")
      
      if(peak_method == 'unif') {
        # first peak
        peak_1 <- runif(
          n = 1, 
          max = start_1,
          min = tsite$end[1]
        ) |>
          floor()
        
        # cat('First peak: \n')
        # print(peak_1)
        
        # last peak
        peak_last <- runif(
          n = 1, 
          max = tsite$start[nrow(tsite)],
          min = end_1
        ) |> 
          floor()
        
        # cat('Last peak: \n')
        # print(peak_last)
        peaks_all <- c(peak_1, peak_last)
        
        if(nrow(tsite) > 2) {
          
          # cat('\nSampling the other peaks.')
          peaks_mid <- c()
          for(i in 2:(nrow(tsite)-1)) { # 2: and -1 because the first and last one we have already
            peak_mid <- runif(
              n = 1,
              max = tsite$start[i],
              min = tsite$end[i]
            ) |>
              floor() 
            
            # add it to the list
            peaks_mid <- c(peaks_mid, peak_mid)
            
            # cat(paste0('\nPeak ', i, ': \n'))
            # print(peak_mid)
            
          }
          # make a single list for all peaks
          peaks_all <- c(peak_1, peaks_mid, peak_last)
        } 
        
      } else if(peak_method == 'norm') {
        
        peak_1 <- norm_peak(start = start_1, end = tsite$end[1], peak_sd_perc = peak_sd_perc)
        
        # cat('First peak: \n')
        # print(peak_1)
        
        # the last phase lasts between its start and its sampled end (end_1)
        peak_last <- norm_peak(start = tsite$start[nrow(tsite)], end = end_1, peak_sd_perc = peak_sd_perc)

        # cat('Last peak: \n')
        # print(peak_last)
        peaks_all <- c(peak_1, peak_last)
        
        if(nrow(tsite) > 2) {
          
          # cat('\nSampling the other peaks.')
          peaks_mid <- c()
          
          for(i in 2:(nrow(tsite)-1)) { # 2: and -1 because the first and last one we have already
            
            peak_mid <- norm_peak(start = tsite$start[i], end = tsite$end[i], peak_sd_perc = peak_sd_perc)

            # add it to the list
            peaks_mid <- c(peaks_mid, peak_mid)
            
            # cat(paste0('\nPeak ', i, ': \n'))
            # print(peak_mid)
            
          }
          # make a single list for all peaks
          peaks_all <- c(peak_1, peaks_mid, peak_last)
        } 
        
      }
      
      years_all <- c(start_1, peaks_all, end_1)
    }  
    
    # Build area values to couple with years
    # 0.1 as min area (to start a site) and area for each phase. repeat the last for the end date
    area_values <- c(0.1, tsite[[area_col]], tsite[[area_col]][nrow(tsite)])
    # here we assume the site ends after the phase but we could add a NA/0 for sites that are no longer occupied by the last phase
    
    df <- data.frame(
      id    = id, 
      start = c(tsite$start[1], tsite$start, tsite$start[nrow(tsite)]),
      end   = c(tsite$end[1], tsite$end, tsite$end[nrow(tsite)]),
      year = years_all,
      area = area_values, 
      row.names = NULL
    )
    # if the site has its last peak before the a user defined phase, the area at t = end_1 should be 0 (abandonment)
    if(df$year[nrow(df)] > terminus) {
      df$area[nrow(df)] <- 0
    }
    output[[as.character(id)]] <- df
  }
  return(do.call(rbind, output))
}

### run examples 
# terminus indicates the start year of the last phase. If a site did not get to it then its last area would be forced to be 0
# t1 <- sample_dates(test, terminus = 510)
# t2 <- sample_dates(test, start_method = 'exp', end_method = 'exp', perc = 0.1, terminus = 510)
# ts2 <- t2[t2$id == 200,]

#' Monte Carlo simulation of site trajectories
#' wraps sample_dates to MC sims
#'
#' Validates `sites` once, then repeats [sample_dates()] + [growth_rate()].
#'
#' @inheritParams sample_dates
#' @param iterations Number of simulations.
#' @param seed Optional integer; set once at the start for reproducibility.
#' @param progress_every Print progress every this many iterations (`NULL` = silent).
#' @return Data frame with all iterations stacked and an `iteration` column.
run_mc <- function(sites, iterations = 1000, 
                   site_id_col = "Sitio", area_col = "Area",
                   start_method = 'unif', end_method = 'unif', perc = 5,
                   peak_method = 'unif', peak_sd_perc = .1, terminus = 1) {
  
  results_list <- list()  
  
  for(i in 1:iterations) { 
    
    if(i %% 100 == 0) cat(paste0("Iteration ", i, "/", iterations, "\n"))  # Optional progress
    
    tmp <- sample_dates(sites = sites, site_id_col = site_id_col,
                        start_method = start_method, end_method = end_method,
                        perc = perc, peak_method = peak_method, 
                        peak_sd_perc = peak_sd_perc, terminus = terminus) |> 
      growth_rate()
    
    tmp$iteration <- i
    results_list[[i]] <- tmp
  }
  
  # Combine and return results
  all_results <- do.call(rbind, results_list)
  return(all_results)
}