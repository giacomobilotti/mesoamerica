# #### Plot ----
# # a good function to create your own palettes with greyscale
# # scales::alpha("steelblue", 0.2)
# plot_site_cagr <- function(site, legend = TRUE, 
#                            col_med = 'steelblue', col_mean = 'skyblue', ID = TRUE,
#                            col_0 = 'grey10', col_95 = '#4682B433', col_50 = '#4682B44C') {
#   
#   required_cols <- c("median", "med_year", "q025", "q975", "q25", "q75")
#   missing_cols <- setdiff(required_cols, colnames(site))
#   
#   if (length(missing_cols) > 0)
#     stop("Missing required columns: ", paste(missing_cols, collapse = ", "), call. = FALSE)
#   
#   x_lim <- c(bcad_to_bp(max(site$start, na.rm = TRUE), bc_to_bp = FALSE),
#              bcad_to_bp(min(site$end, na.rm = TRUE), bc_to_bp = FALSE))
#   # Plot CAGR with SD
#   if(ID == TRUE) {
#     plot(site$med_year, site$median,
#          type = "b", pch = 16, col = NA,
#          ylim = range(c(site$q025[-nrow(site)], site$q975[-nrow(site)]), na.rm = TRUE),
#          xlim = x_lim,
#          xlab = "Year (BC/AD)", ylab = "CAGR",
#          main = paste0("Growth Rate for Site ", site$id[1])) 
#   } else if(ID == FALSE) {
#     plot(site$med_year, site$median,
#          type = "b", pch = 16, col = NA,
#          ylim = range(c(site$q025[-nrow(site)], site$q975[-nrow(site)]), na.rm = TRUE),
#          xlim = x_lim,
#          xlab = "Year (BC/AD)", ylab = "CAGR",
#          main = "Growth Rate" )
#   } else {
#     stop("TRUE or FALSE expected for ID.")
#   }
#   
#   # Add confidence interval polygon
#   polygon(
#     c(site$med_year[-nrow(site)], rev(site$med_year[-nrow(site)])),
#     c(site$q025[-nrow(site)], rev(site$q975[-nrow(site)])),
#     col = col_95, border = NA
#   )
#   polygon(
#     c(site$med_year[-nrow(site)], rev(site$med_year[-nrow(site)])),
#     c(site$q25[-nrow(site)], rev(site$q75[-nrow(site)])),
#     col = col_50, border = NA
#   )
#   
#   # Add mean line
#   points(site$med_year, site$median, type = 'b', pch = 19,
#          col = col_med, lwd = 2)
#   lines(site$med_year, site$mean,
#         col = col_mean, lwd = 2, lty = 2)
#   
#   # Add horizontal line at 0
#   abline(h = 0, lty = 2, col = col_0)
#   
#   if(legend == TRUE) {
#     legend("topleft", 
#            legend = c("Median", "Mean", "50% CI", "95% CI"),
#            col = c(col_med, col_mean, col_50, col_95),
#            lty = c(1,2,1,1), lwd = c(2, 2, 10, 10), 
#            pch = c(19, NA, NA, NA), bty = 'n') 
#   }
# }
# # spaghetti plot function (valid for area and growth trajectories)
# plot_spaghetti <- function(site, summary_data, iter_num = 50, seed = 1234, type = "growth_cagr",
#                            median_col = "skyblue", x_lim = NULL, y_lim = NULL) {
#   
#   match.arg(type, choices = c("growth_cagr", "growth_linear", "area"))
#   
#   set.seed(seed)
#   
#   sample_iterations <- sample(unique(site$iteration), iter_num)
#   site_sample <- site[site$iteration %in% sample_iterations, ]
#   
#   if(is.null(x_lim)) {
#     # careful: END < START in years BP 
#     x_lim <- c(bcad_to_bp(max(site$start, na.rm = TRUE), bc_to_bp = FALSE),
#                bcad_to_bp(min(site$end, na.rm = TRUE), bc_to_bp = FALSE))
#   }
#   if(is.null(y_lim)) {
#     y_lim <- c(
#       min(site[[type]], na.rm = TRUE) - 0.1*min(site[[type]], na.rm = TRUE),
#       max(site[[type]], na.rm = TRUE) + 0.1*max(site[[type]], na.rm = TRUE)
#     )
#   }
#   
#   cap_type <- strsplit(type, "_")[[1]][1]
#   plot(NULL, xlim = x_lim, ylim = y_lim, xlab = "Year", 
#        ylab = type, 
#        main = paste0("Site ", unique(site$id), " ", cap_type, " trajectories (", iter_num, " samples)")
#   )
#   
#   for(iter in sample_iterations) {
#     tmp <- site_sample[site_sample$iteration == iter, ]
#     # for safety, but not necessary
#     tmp <- tmp[order(tmp$year, decreasing = TRUE), ]
#     lines(bcad_to_bp(tmp$year, bc_to_bp = FALSE), 
#           tmp[[type]], col = rgb(0, 0, 0, 0.2))
#     
#   }
#   
#   if(type == "growth_cagr") {
#     abline(h = 0, lty = 2, col = "gray50")
#     # Add median on top
#     lines(summary_data$med_year, summary_data$median, col = median_col, lwd = 3)
#   } else if(type == "growth_linear") {
#     abline(h = 0, lty = 2, col = "gray50")
#     # Add median on top
#     lines(summary_data$med_year, summary_data$med_lin, col = median_col, lwd = 3)
#   } else if(type == "area") {
#     lines(summary_data$med_year, summary_data$area, col = median_col, lwd = 3)
#   }
#   abline(v = bcad_to_bp(summary_data$start, bc_to_bp = FALSE), lty = 2, lwd =.75)
#   
# } 