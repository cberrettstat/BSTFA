#' Utah Minimum Temperatures
#'
#' Zero-centered daily minimum temperatures averaged across 30-day windows from 1919 to 2014 across the US state of Utah; also includes dates, coordinates, and station names. Originally collected from the Utah Climate Center.
#'
#' @format A data set with 4 variables:
#' \describe{
#'   \item{TemperatureVals}{A 1251 by 146 matrix of zero-centered 30-day average daily minimum temperatures from 1912 through 2014. Missing observations are denoted using \code{NA}.}
#'   \item{Dates}{A vector of length 1251 and class \code{Date} providing the day of each observation in the same order as the rows of \code{TemperatureVals}.  Note that this package expects observation times to be regularly spaced.}
#'   \item{Coords}{A 142 by 2 data frame containing the longitude (first variable) and latitude (second variable) of measured locations.}
#'   \item{Locations}{A character vector of length 146 containing the station names for measured locations in the same order as the columns of \code{TemperatureVals} and the rows of \code{Coords}.}
#' }
#' @source \url{https://climate.usu.edu}
"utahDataList"


#' Output of BSTFA evaluated on a simulated data set
#'
#' 'bstfa' object named \code{out.sim} containing the output from running the BSTFA function on a small simulated data set. The data are 79 observations every 14 days from 2001 to 2003 at 70 of 400 locations on a 20 by 20 grid, with no missing values. The model was fit with \code{set.seed(173)}, 1000 MCMC iterations, \code{thin = 2} (250 saved draws), and factors fixed at locations 33, 31, 7, and 49. The script \code{data-raw/out.sim.R} in the package source creates the data set.
#'
#' @format See \code{help(BSTFA)} for details of what is included as output from the BSTFA function.
#' @examples
#' data(out.sim)
#' dim(out.sim$ymat)
"out.sim"


