#' Historical data on AAPL stock
#'@description
#' Historical data for AAPL
#'
#'@details
#' A historical data set containing price information on AAPL
#'
#'

#' @format A data frame with 121 observations and 4 variables:
#' \describe{
#'  \item{date}{The date on which the observation was taken.}
#'   \item{Open}{The opening price of the stock, in dollars.}
#'   \item{Close}{The closing price of the stock, in dollars}
#'   \item{Return}{The daily return of the stock, measured as Close Price/Previous Day Close Price-1.}
#'   \item{Day}{The trading day number since the start of the observation.  This eliminates the time gap for weekends and holidays.}
#'   ...
#' }
"AAPL"
