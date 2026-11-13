#### Date conversion ----
# Adapted from rcarbon::BCADtoBP() / BPtoBCAD() (https://cran.r-project.org/package=rcarbon).
# Since this is the only function needed from that package I modified it according to the specific needs and stored locally.


#' Convert calendar years (BC/AD) to years BP
#'
#' BC years are negative, AD years positive; there is no year 0.
#' BP is counted from 1950 AD. Years after 1950 AD return negative BP.
#'
#' @param x Numeric vector of BC/AD years (BC negative) or BP. `NA` is allowed.
#' @param bc_to_bp Convert from BC/AD to BP (TRUE) or the opposite (FALSE).
#' @return Numeric vector of years BP or BC/AD.

bcad_to_bp <- function (x, bc_to_bp = TRUE) {
  index <- !is.na(x)
  if(bc_to_bp == TRUE) {
    if (any(x[index] == 0)) {
      stop("0 BC/AD is not a valid year.")
    }
    
    res <- matrix(c(x, rep(NA, length(x))), ncol = 2)
    res[index & x > 0, 2] <- abs(res[index & x > 0, 1] - 1950)
    res[index & x < 0, 2] <- abs(res[index & x < 0, 1] - 1949)
    return(res[, 2]) 
  } else if(bc_to_bp == FALSE) {
    
    if (any(x[index] < 0)) {
      stop("Post-bomb dates (<0 BP) are not currently supported.")
    }
    res <- matrix(c(x, rep(NA, length(x))), ncol = 2)
    res[index & x < 1950, 2] <- 1950 - res[index & x < 1950, 
                                           1]
    res[index & x >= 1950, 2] <- 1949 - res[index & x >= 1950, 
                                            1]
    return(res[, 2])
  }
}