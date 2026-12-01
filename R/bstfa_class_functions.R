##### Functions for bstfa objects #####

#' Summary for 'bstfa' Objects
#'
#' This function provides posterior mean, standard deviations, and probabilities of being greater than 0 of interpretable parameters. 
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.
#' @returns A data frame containing the following elements:
#' \describe{
#'   \item{post.mean}{Posterior mean of parameters for each observed location.}
#'   \item{post.sd}{Posterior standard deviation of parameters for each observed location.}
#'   \item{post.pgt0}{Posterior probability that the parameter is greater than 0, if relevant.}
#' }
#' @author Candace Berrett and Adam Simpson
#' @examples
#' summary(out.sim)
#' @export 
summary.bstfa <- function(object, ...){
  
  #Collect row names for data frame
  station.names <- row.names(object$coords)
  
  #posterior summaries of spatially-dependent mean
  if(object$mean==TRUE){
    postm.mu <- apply(object$mu, 2, mean)
    postsd.mu <- apply(object$mu, 2, sd)
    postp.mu <- apply(object$mu>0, 2, mean)
    df.names <- paste0(station.names, ".mu")
  }else{
    postm.mu <- NULL
    postsd.mu <- NULL
    postp.mu <- NULL
    df.names <- NULL
  }
  
  #posterior summaries of spatially-dependent linear component
  if(object$linear==TRUE){
    postm.beta <- apply(object$beta, 2, mean)
    postsd.beta <- apply(object$beta, 2, sd)
    postp.beta <- apply(object$beta>0, 2, mean)
    df.names <- c(df.names, paste0(station.names, ".beta"))
  }else{
    postm.beta <- NULL
    postsd.beta <- NULL
    postp.beta <- NULL
    df.names <- c(df.names, NULL)
  }
  
  #posterior summary of residual standard deviation
  postm.sig <- mean(sqrt(object$sig2))
  postsd.sig <- sd(sqrt(object$sig2))
  postp.sig <- NA
  df.names <- c(df.names, 'sigma')
  
  mysum <- data.frame(post.mean=c(postm.mu, postm.beta, postm.sig), post.sd=c(postsd.mu, postsd.beta, postsd.sig), post.pgt0=c(postp.mu, postp.beta, postp.sig))
  row.names(mysum) <- df.names
  
  return(mysum)
  
}


#' Basic Plotting for 'bstfa' Objects
#'
#' This function calls appropriate plotting functions for different bstfa parameters. For more control over specific plotting features, use \code{plot_spatial_param}, \code{plot_factor}, \code{plot_annual}, \code{plot_location}, and \code{map_spatial_param}. 
#' @param x A bstfa object.
#' @param ... Additional arguments passed to or from other methods.
#' @param plot.param Parameter to plot for \code{type='map'} or \code{type='basic'}: one of 'mu', 'beta', or 'lambda'.  Default is 'beta'.
#' @param type One of 'map' (default; see \code{map_spatial_param}), 'basic' (see \code{plot_spatial_param}), 'location' (see \code{plot_location}), 'annual' (see \code{plot_annual}), or 'factor' (see \code{plot_factor}).
#' @param location If \code{type='annual'} or \code{type='location'}, either a single integer indicating the location in the data set to plot or a vector of length 2 providing the longitude and latitude of the new location.
#' @param loadings If \code{plot.param='lambda'}, an integer indicating which factor loading to plot.
#' @param factor If \code{type='factor'}, an integer or vector of integers specifying which factor(s) to plot.
#' @returns A plot of the selected parameter or variable.  If \code{type} is 'map' or 'basic' and \code{plot.param} was not estimated in the model fit, a message is shown and the note is returned invisibly as a character string.  
#' @author Candace Berrett and Adam Simpson
#' @examples
#' plot(out.sim, fine=25)
#' @export 
plot.bstfa <- function(x, ..., plot.param='beta', type='map', location=1, loadings=NULL, factor=1){
  
  out <- x
  
  if(plot.param=="beta"){var.to.plot <- "slope"}
  if(plot.param=="mu"){var.to.plot <- "mean"}
  if(plot.param=="lambda"){var.to.plot <- "loading"}
  
  if(type %in% c("map", "basic")){
    if(!plot.param %in% c("beta", "mu", "lambda")){stop("This type of plot requires a plot.param to be one of 'beta', 'mu', or 'lambda'.")}
    if(!.bstfa_param_available(out, plot.param)){
      note <- .bstfa_unavailable_note(plot.param)
      message(note)
      return(invisible(note))
    }
  }

  if(type=="map"){
    print(map_spatial_param(out, parameter=var.to.plot, loadings=loadings, type='mean', ...))
  }

  if(type=="basic"){
    print(plot_spatial_param(out, parameter=var.to.plot, loadings=loadings, type='mean'))
  }
  
  if(type=="location"){
    plot_location(out, location=location)
  }
  
  if(type=="annual"){
    plot_annual(out, location=location)
  }
  
  if(type=="factor"){
    plot_factor(out, factor=factor, together=TRUE)
  }
  
  invisible(NULL)
}


#' Print for 'bstfa' Objects
#'
#' This function prints the names and properties of a 'bstfa' object. 
#' @param x A bstfa object.
#' @param ... Additional arguments passed to or from other methods.
#' @returns A data frame containing the following elements:
#' \describe{
#'   \item{post.mean}{Posterior mean of parameters for each observed location.}
#'   \item{post.sd}{Posterior standard deviation of parameters for each observed location.}
#'   \item{post.pgt0}{Posterior probability that the parameter is greater than 0, if relevant.}
#' }
#' @author Candace Berrett and Adam Simpson
#' @examples
#' print(out.sim)
#' @export
print.bstfa <- function(x, ...){
  
  out <- x
  variable <- c("mu", "alpha.mu", "tau2.mu", "beta", "alpha.beta", 
                "tau2.beta", "xi", "alpha.xi", "tau2.xi", "F.tilde", 
                "alphaT", "Lambda.tilde", "alphaS", "tau2.lambda", 
                "sig2", "y.missing", "time.data", "setup.time", "model.matrices", 
                "factors.fixed", "iters", "y", "missing", "doy", "knots.spatial", 
                "knots.load", "draws")
  description <- c(paste("An mcmc object of size",  out$draws, "by",out$n.locs, "containing posterior draws for the mean of each location."),
  paste("An mcmc object of size", out$draws, "by",  out$n.spatial.bases, "containing posterior draws for the coefficients modeling the mean process."),
  paste("An mcmc object of size", out$draws, "by 1 containing the posterior draws for the variance of the mean process."),
  paste("An mcmc object of size", out$draws, "by", out$n.locs, "containing the posterior draws for the increase/decrease (slope) across time for each location."),
  paste("An mcmc object of size", out$draws, "by", out$n.spatial.bases, "containing posterior draws for the coefficients modeling the slope."),
  paste("An mcmc object of size", out$draws, "by 1 containing posterior draws of the variance of the slopes."),
  paste("An mcmc object of size", out$draws, "by", out$n.seasn.knots*out$n.locs, "containing posterior draws for the coefficients of the seasonal process."),
  paste("An mcmc object of size", out$draws, "by", out$n.spatial.bases*out$n.seasn.knots, "containing posterior draws for the coefficients modeling each coefficient of the seasonal process."),
  paste("An mcmc object of size", out$draws, "by", out$n.seasn.knots, "containing posterior draws of the variance of the coefficients of the seasonal process."),
  paste("An mcmc object of size", out$draws, "by", out$n.times*out$n.factors, "containing posterior draws of the residual factors."),
  paste("An mcmc object of size", out$draws, "by", out$n.factors*out$n.temp.bases, "containing posterior draws of the coefficients for the factor temporally-dependent process."),
  paste("An mcmc object of size", out$draws, "by", out$n.factors*out$n.locs, "containing posterior draws of the loadings for each location."),
  paste("An mcmc object of size", out$draws, "by", out$n.factors*out$n.load.bases, "containing posterior draws of the coefficients for the loadings spatial process."),
  paste("An mcmc object of size", out$draws, "by 1 containing posterior draws of the variance of the loadings spatial process."),
  paste("An mcmc object of size", out$draws, "by 1 containing posterior draws of the residual variance of the data."),
  if(is.matrix(out$y.missing)) paste("A matrix of size", sum(out$missing), "by", out$draws, "containing posterior draws of the missing observations.") else "NA",
  paste("A data frame of size", out$iters, "by 6 containing the time it took to sample each parameter for every iteration."),
  paste("A difftime object containing the time the model setup took."),
  "A list containing the matrices used for each modeling process.",  
  paste("A vector of length", out$n.factors, "giving the location indices of the fixed loadings."),
  "A scalar returning the number of MCMC iterations.",
  paste("A vector of the", out$n.times*out$n.locs, "observations."),
  "A logical vector indicating whether that element's observation was missing or not.",
  paste("A numeric vector of length", out$n.times, "containing the day of year for each element in the original dates."),
  ifelse(out$spatial.style=="grid",  paste("A list of length", out$knot.levels, "containing the coordinates for all knots at each resolution."), "NA"),
  ifelse(out$load.style=="grid", paste("A list of length", out$knot.levels, "containing the coordinates for all knots at each resolution."), "NA"),
  "The number of saved MCMC iterations after removing the burn-in and thinning.")
  
  obj <- data.frame(variable=variable, description=description)
  
  for(jj in 1:nrow(obj)){
    cat(obj[jj,1], obj[jj,2], "\n")
  }
  
  return(invisible(x))
  
}



### Internal helpers for the S3 methods below

# Model flag that must be TRUE for each plot.param to exist in the fit
.bstfa_param_flag <- c(mu="mean", beta="linear", lambda="factors")

.bstfa_param_available <- function(out, plot.param){
  isTRUE(out[[.bstfa_param_flag[[plot.param]]]])
}

.bstfa_unavailable_note <- function(plot.param){
  paste0("Parameter '", plot.param, "' is not available in this model fit, because the model was fit with ",
         .bstfa_param_flag[[plot.param]], " = FALSE.")
}

# Consecutive blocks of 1:n, so draws are processed in chunks
.bstfa_chunks <- function(n, size=200){
  split(seq_len(n), ceiling(seq_len(n)/size))
}

# Keep only the posterior draws in idx, as plain matrices, so predictBSTFA() can be reused
.bstfa_subset_draws <- function(out, idx){
  out$draws <- length(idx)
  for(nm in c("mu", "beta", "xi", "F.tilde", "Lambda.tilde", "sig2")){
    if(length(dim(out[[nm]])) == 2){
      out[[nm]] <- as.matrix(out[[nm]])[idx, , drop=FALSE]
    }
  }
  out
}

# Posterior draws of the mean function (no residual noise), in c(ymat) order
.bstfa_mean_draws <- function(out, idx=seq_len(out$draws)){
  as.matrix(predictBSTFA(.bstfa_subset_draws(out, idx), type='all', pred.int=FALSE))
}

# Observed values in c(ymat) order, with NA where the observation is missing
.bstfa_observed <- function(out){
  ifelse(out$missing, NA, out$y)
}

# Dates by stations dimnames for n.times by n.locs matrices
.bstfa_dimnames <- function(out){
  list(if(is.null(out$dates)) NULL else as.character(out$dates), rownames(out$coords))
}


#' Posterior mean fitted values for 'bstfa' Objects
#'
#' This function returns the posterior mean of the fitted mean function (spatial mean, linear trend, seasonal component, and factor-loading product) at each date and location.  Residual noise is not included.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A matrix of size \code{n.times} by \code{n.locs} with dates as row names and station names as column names.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' head(fitted(out.sim))
#' @export
fitted.bstfa <- function(object, ...){

  fit.sum <- 0
  for(idx in .bstfa_chunks(object$draws)){
    fit.sum <- fit.sum + rowSums(.bstfa_mean_draws(object, idx))
  }
  fit <- matrix(fit.sum/object$draws, nrow=object$n.times, ncol=object$n.locs)
  dimnames(fit) <- .bstfa_dimnames(object)
  fit

}


#' Residuals for 'bstfa' Objects
#'
#' This function returns the observed values minus the posterior mean fitted values from \code{fitted()}.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A matrix of size \code{n.times} by \code{n.locs}.  Entries for missing observations are \code{NA}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' head(residuals(out.sim))
#' @export
residuals.bstfa <- function(object, ...){

  obs <- matrix(.bstfa_observed(object), nrow=object$n.times, ncol=object$n.locs,
                dimnames=.bstfa_dimnames(object))
  obs - fitted.bstfa(object)

}


#' Residual standard deviation for 'bstfa' Objects
#'
#' This function returns the posterior mean of the residual standard deviation, \code{mean(sqrt(sig2))}, the same quantity reported by \code{summary()}.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A numeric scalar.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' sigma(out.sim)
#' @export
sigma.bstfa <- function(object, ...){

  mean(sqrt(as.numeric(object$sig2)))

}


#' Log-likelihood for 'bstfa' Objects
#'
#' This function returns the posterior mean of the log-likelihood of the observed (non-missing) values, averaged over all saved draws.  The \code{df} attribute is \code{NA} because the effective number of parameters is not defined for this Bayesian model, so \code{AIC()} and \code{BIC()} return \code{NA}.  For pointwise log-likelihood values, use \code{computeLogLik()}.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns An object of class \code{'logLik'}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' logLik(out.sim)
#' @export
logLik.bstfa <- function(object, ...){

  obs <- which(!object$missing)
  y <- as.numeric(object$y)[obs]
  sig <- sqrt(as.numeric(object$sig2))
  ll.draws <- unlist(lapply(.bstfa_chunks(object$draws), function(idx){
    fit <- .bstfa_mean_draws(object, idx)[obs, , drop=FALSE]
    colSums(dnorm(y - fit, mean=0, sd=rep(sig[idx], each=length(obs)), log=TRUE))
  }))
  structure(mean(ll.draws), df=NA_real_, nobs=length(obs), class="logLik")

}


#' Deviance for 'bstfa' Objects
#'
#' This function returns the posterior mean deviance, \code{-2 * logLik(object)}, as in Spiegelhalter et al. (2002), computed over the observed values.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A numeric scalar.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' deviance(out.sim)
#' @export
deviance.bstfa <- function(object, ...){

  -2 * as.numeric(logLik.bstfa(object))

}


#' Number of observations for 'bstfa' Objects
#'
#' This function returns the number of non-missing observations used to fit the model.
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns An integer scalar.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' nobs(out.sim)
#' @export
nobs.bstfa <- function(object, ...){

  sum(!object$missing)

}


#' Predictions for 'bstfa' Objects
#'
#' This function is a thin wrapper around \code{predictBSTFA()}.  With \code{newdata=NULL} (default), it predicts at all observed locations.  With \code{newdata} an integer vector of observed location indices, it predicts at those locations.  With \code{newdata} an n by 2 matrix of longitude-latitude coordinates, it predicts at new locations.
#' @param object A bstfa object.
#' @param newdata Optional integer vector of observed location indices, or a matrix of new coordinates.  See above.
#' @param type One of \code{all}, \code{mean} (default), \code{median}, \code{ub}, or \code{lb}.  See \code{predictBSTFA()}.
#' @param ci.level If \code{type='lb'} or \code{'ub'}, the percentiles for the posterior interval.
#' @param new_x If the original model included covariates \code{x}, include the same covariates for prediction at new locations.
#' @param pred.int Logical scalar indicating whether to include additional uncertainty for posterior predictive intervals.  Default is \code{FALSE}.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A matrix or vector of predicted values.  See \code{predictBSTFA()}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' predict(out.sim, newdata=1:2)
#' @export
predict.bstfa <- function(object, newdata=NULL, type='mean', ci.level=c(0.025, 0.975),
                          new_x=NULL, pred.int=FALSE, ...){

  predictBSTFA(out=object, location=newdata, type=type, ci.level=ci.level,
               new_x=new_x, pred.int=pred.int)

}


#' Posterior predictive simulation for 'bstfa' Objects
#'
#' This function draws \code{nsim} posterior predictive data sets.  Each simulation uses a posterior draw sampled uniformly with replacement, adds Gaussian noise with that draw's residual variance to its mean function, and covers all \code{n.times*n.locs} entries, including originally missing ones.
#' @param object A bstfa object.
#' @param nsim Number of simulated data sets.  Default is \code{1}.
#' @param seed Optional integer passed to \code{set.seed()} before simulating.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns A data frame with \code{n.times*n.locs} rows, ordered as \code{c(ymat)}, and \code{nsim} columns named \code{sim_1}, ..., \code{sim_nsim}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' simulate(out.sim, nsim=2, seed=4187)
#' @export
simulate.bstfa <- function(object, nsim=1, seed=NULL, ...){

  if(!is.null(seed)){set.seed(seed)}
  idx <- sample.int(object$draws, nsim, replace=TRUE)
  mu <- .bstfa_mean_draws(object, idx)
  sig <- sqrt(as.numeric(object$sig2)[idx])
  sims <- as.data.frame(mu + matrix(rnorm(length(mu), 0, rep(sig, each=nrow(mu))), nrow=nrow(mu)))
  names(sims) <- paste0("sim_", seq_len(nsim))
  sims

}


### Accessors for bstfa objects

# Posterior mean, sd, and interval bounds for each column of a draws matrix
.bstfa_summarize <- function(sub, ci.level){
  data.frame(mean=colMeans(sub), sd=apply(sub, 2, sd),
             lower=apply(sub, 2, quantile, probs=ci.level[1], names=FALSE),
             upper=apply(sub, 2, quantile, probs=ci.level[2], names=FALSE))
}


#' Posterior draws for one parameter of a 'bstfa' Object
#'
#' This function returns the saved MCMC draws for a single parameter, so users do not need to access the object's internal slots directly.
#' @param out A bstfa object.
#' @param param Name of the parameter: one of \code{"mu"}, \code{"alpha.mu"}, \code{"tau2.mu"}, \code{"beta"}, \code{"alpha.beta"}, \code{"tau2.beta"}, \code{"xi"}, \code{"alpha.xi"}, \code{"tau2.xi"}, \code{"F.tilde"}, \code{"alphaT"}, \code{"Lambda.tilde"}, \code{"alphaS"}, \code{"tau2.lambda"}, \code{"sig2"}, or \code{"y.missing"}.
#' @returns An mcmc object with one row per saved draw.  For \code{"y.missing"}, a matrix with one row per missing observation and one column per draw.  Gives an error if the parameter was not estimated for this model.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' dim(get_draws(out.sim, "beta"))
#' @export
get_draws <- function(out, param){

  valid <- c("mu", "alpha.mu", "tau2.mu", "beta", "alpha.beta", "tau2.beta",
             "xi", "alpha.xi", "tau2.xi", "F.tilde", "alphaT", "Lambda.tilde",
             "alphaS", "tau2.lambda", "sig2", "y.missing")
  param <- match.arg(param, valid)
  x <- out[[param]]
  if(!is.matrix(x)){
    stop(paste0("'", param, "' was not estimated for this model."))
  }
  x

}


#' Posterior summaries of loadings for 'bstfa' Objects
#'
#' This function returns the posterior loadings (\code{Lambda.tilde}) for each location and factor.  Loadings are identified only through the fixed locations in \code{factors.fixed}, so summaries for other loadings should be interpreted with care.
#' @param out A bstfa object.
#' @param factor Integer vector of factors to return.  Default is all factors.
#' @param summarize Logical scalar.  If \code{TRUE} (default), return a data frame of posterior summaries.  If \code{FALSE}, return an mcmc object of the draws, with one column per location within each factor.
#' @param ci.level Numeric vector of length 2 giving the lower and upper quantiles of the interval.  Default is \code{c(0.025, 0.975)}.
#' @returns If \code{summarize=TRUE}, a data frame with one row per location and factor containing \code{station}, \code{factor}, \code{mean}, \code{sd}, \code{lower}, and \code{upper}.  Otherwise an mcmc object.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' head(get_loadings(out.sim))
#' @export
get_loadings <- function(out, factor=NULL, summarize=TRUE, ci.level=c(0.025, 0.975)){

  factor <- if(is.null(factor)) seq_len(out$n.factors) else factor
  grid <- expand.grid(loc=seq_len(out$n.locs), factor=factor)
  # Each location's loadings occupy one row of Lambda.tilde, factors varying fastest (see predictBSTFA)
  cols <- (grid$loc - 1)*out$n.factors + grid$factor
  sub <- as.matrix(get_draws(out, "Lambda.tilde"))[, cols, drop=FALSE]

  if(!summarize){
    return(coda::as.mcmc(sub))
  }
  stations <- rownames(out$coords)
  if(is.null(stations)) stations <- seq_len(out$n.locs)
  data.frame(station=stations[grid$loc], factor=grid$factor, .bstfa_summarize(sub, ci.level))

}


#' Posterior summaries of factors for 'bstfa' Objects
#'
#' This function returns the posterior latent factors (\code{F.tilde}) for each time point and factor.
#' @param out A bstfa object.
#' @param factor Integer vector of factors to return.  Default is all factors.
#' @param summarize Logical scalar.  If \code{TRUE} (default), return a data frame of posterior summaries.  If \code{FALSE}, return an mcmc object of the draws, with one column per time point within each factor.
#' @param ci.level Numeric vector of length 2 giving the lower and upper quantiles of the interval.  Default is \code{c(0.025, 0.975)}.
#' @returns If \code{summarize=TRUE}, a data frame with one row per time point and factor containing \code{time}, \code{date} (when \code{dates} are stored in the object), \code{factor}, \code{mean}, \code{sd}, \code{lower}, and \code{upper}.  Otherwise an mcmc object.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' head(get_factors(out.sim, factor=1))
#' @export
get_factors <- function(out, factor=NULL, summarize=TRUE, ci.level=c(0.025, 0.975)){

  factor <- if(is.null(factor)) seq_len(out$n.factors) else factor
  grid <- expand.grid(time=seq_len(out$n.times), factor=factor)
  # Each factor occupies a block of n.times columns of F.tilde, time varying fastest (see predictBSTFA)
  cols <- (grid$factor - 1)*out$n.times + grid$time
  sub <- as.matrix(get_draws(out, "F.tilde"))[, cols, drop=FALSE]

  if(!summarize){
    return(coda::as.mcmc(sub))
  }
  dates <- if(is.null(out$dates)) NULL else as.character(out$dates)[grid$time]
  data.frame(time=grid$time, date=dates, factor=grid$factor, .bstfa_summarize(sub, ci.level))

}


#' Observed data and dimensions for 'bstfa' Objects
#'
#' This function returns the observed data matrix with \code{NA} for missing entries, along with the dates, coordinates, and model dimensions.
#' @param out A bstfa object.
#' @returns A list with elements \code{y} (an \code{n.times} by \code{n.locs} matrix with \code{NA} for missing observations), \code{dates}, \code{coords}, \code{n.times}, \code{n.locs}, \code{n.factors}, and \code{n.draws}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' names(get_data(out.sim))
#' @export
get_data <- function(out){

  list(y=matrix(.bstfa_observed(out), nrow=out$n.times, ncol=out$n.locs,
                dimnames=.bstfa_dimnames(out)),
       dates=out$dates, coords=out$coords, n.times=out$n.times, n.locs=out$n.locs,
       n.factors=out$n.factors, n.draws=out$draws)

}


#' Coefficients for 'bstfa' Object
#'
#' This function provides the posterior mean values for main-effects coefficients. 
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.
#' @returns A numeric vector for BSTFA model coefficients.  Names of the values are labeled using the station name then the parameter.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' coef(out.sim)
#' @export 
coef.bstfa <- function(object, ...){
  
  out <- object
  
  #Collect row names for data frame
  station.names <- row.names(out$coords)
  
  #posterior summaries of spatially-dependent mean
  if(out$mean){
    postm.mu <- apply(out$mu, 2, mean)
    df.names <- paste0(station.names, ".mu")
  }else{
    postm.mu <- NULL
    df.names <- NULL
  }
  
  #posterior summaries of spatially-dependent linear component
  if(out$linear){
    postm.beta <- apply(out$beta, 2, mean)
    df.names <- c(df.names, paste0(station.names, ".beta"))
  }else{
    postm.beta <- NULL
    df.names <- c(df.names, NULL)
  }
  
  #posterior summaries of seasonal spline coefficients
  if(out$seasonal){
    xi.nms <- expand.grid(paste0("xi.knot", 1:out$n.seasn.knots), station.names)
    xi.nms <- paste0(xi.nms$Var2, ".",  xi.nms$Var1)
    postm.xi <- apply(out$xi, 2, mean)
    df.names <- c(df.names, xi.nms)
  }else{
    postm.xi <- NULL
  }
  
  coefficients <- c(postm.mu, postm.beta, postm.xi)
  names(coefficients) <- df.names
  
  return(coefficients)
  
}
