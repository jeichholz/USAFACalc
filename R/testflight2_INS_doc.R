#' Test flight data from Davis air field
#'@description
#' INS data from a test flight at the Davis air field.
#'
#'@details
#' A dataset containing recordings from the INS device on a T53 from the Davis airfield.
#'
#'
#' @format A data frame with 184903 observations and 3 variables:
#' \describe{
#'  \item{time}{The time in seconds that the measurement was taken, with 0 corresponding to the INS recorder being turned on.}
#'   \item{dspeed}{The rate of change in the speed of the aircraft, in units of meters per second per second.}
#'   \item{dheading}{The rate of change in the heading of the aircraft, in units of degrees per second.}
#'   ...
#' }
"testflight2_INS"
