#' Structure of a 'bstfa' object
#'
#' \code{BSTFA()} and \code{BSTFAfull()} return a list with class \code{'bstfa'}. Most users need only the methods (\code{print()}, \code{summary()}, \code{coef()}, \code{plot()}, \code{predict()}, \code{simulate()}) and the accessors \code{get_draws()}, \code{get_loadings()}, \code{get_factors()}, \code{get_data()}, \code{get_settings()}, and \code{get_basis()}. The elements are:
#' \describe{
#'   \item{mu, alpha.mu, tau2.mu}{Posterior draws for the spatially-dependent mean, its coefficients, and its variance. Only when \code{mean = TRUE}.}
#'   \item{beta, alpha.beta, tau2.beta}{Posterior draws for the spatially-dependent linear slope, its coefficients, and its variance. Only when \code{linear = TRUE}.}
#'   \item{xi, alpha.xi, tau2.xi}{Posterior draws for the seasonal process, its coefficients, and their variance. Only when \code{seasonal = TRUE}.}
#'   \item{F.tilde, alphaT}{Posterior draws for the temporal factors and their basis coefficients. Each column of \code{F.tilde} stacks one factor over time. Only when \code{factors = TRUE}.}
#'   \item{Lambda.tilde, alphaS, tau2.lambda}{Posterior draws for the factor loadings, their basis coefficients, and their variance. Each column of \code{Lambda.tilde} stacks one location's loadings. Only when \code{factors = TRUE}.}
#'   \item{sig2}{Posterior draws of the residual variance.}
#'   \item{y.missing}{Posterior draws for the missing observations, or \code{NA} when \code{save.missing = FALSE}.}
#'   \item{time.data}{Computation time per iteration for each parameter. \code{NULL} unless \code{save.time = TRUE}.}
#'   \item{setup.time}{Time taken by model setup.}
#'   \item{model.matrices}{Basis function matrices used by the model.}
#'   \item{factors.fixed}{Location indices of the fixed loadings.}
#'   \item{iters, burn, thin, draws}{Number of MCMC iterations, burn-in iterations, thinning interval, and number of saved draws (\code{floor((iters - burn) / thin)}).}
#'   \item{y, ymat, missing}{Observations as a vector (with the most recent imputed values at missing entries), the observed matrix, and a logical vector marking missing entries.}
#'   \item{coords, dates, doy}{Coordinates, dates, and day of year for each time point.}
#'   \item{n.times, n.locs, n.factors}{Model dimensions.}
#'   \item{knots.spatial, knots.load}{Knot coordinates when a \code{'grid'} basis style is used.}
#' }
#' @name bstfa-object
#' @aliases bstfa
NULL
