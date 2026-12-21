#' Test flight data from Davis air field
#'@description
#' GPS data from a test flight at the Davis air field.
#'
#'@details
#' A dataset containing recordings from the GPS device on a T53 from the Davis airfield.
#'
#'
#' @format A data frame with 76474 observations and 5 variables:
#' \describe{
#'  \item{time}{The time in seconds that the measurement was taken, with 0 corresponding to the INS recorder being turned on.}
#'   \item{speed}{The the speed of the aircraft, in units of meters per second.}
#'   \item{heading}{The heading of the aircraft, in units of degrees.}
#'   \item{x}{The east-west position of the aircraft, in units of meters, with 0 corresponding to Davis airfield.}
#'   \item{y}{The north-south position of the aircraft, in units of meters, with 0 corresponding to Davis airfield.}
#'   ...
#' }
"testflight1_GPS"
