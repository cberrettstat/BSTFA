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
#' @param ... Additional arguments passed to the plotting function for the chosen \code{type}, such as \code{fine} for maps, \code{truth} for locations, \code{together} for factors, or \code{yearscale} for slopes.
#' @param plot.param Parameter to plot for \code{type='map'} or \code{type='basic'}: one of 'mu', 'beta', or 'lambda'.  Default is 'beta'.
#' @param type One of 'map' (default; see \code{map_spatial_param}), 'basic' (see \code{plot_spatial_param}), 'location' (see \code{plot_location}), 'annual' (see \code{plot_annual}), or 'factor' (see \code{plot_factor}).
#' @param location If \code{type='map'} and \code{map=TRUE}, the region name to draw, such as \code{'utah'}. If \code{type='annual'} or \code{type='location'}, either a single integer indicating the location in the data set to plot or a vector of length 2 providing the longitude and latitude of the new location.
#' @param loadings If \code{plot.param='lambda'}, an integer indicating which factor loading to plot.
#' @param factor If \code{type='factor'}, an integer or vector of integers specifying which factor(s) to plot.
#' @param draw Logical scalar. If \code{TRUE} (default), draw the plot. If \code{FALSE}, do not draw; return the ggplot object instead. Used only for \code{type='map'} and \code{type='basic'}, so the plot can be combined with other plots, for example with \code{patchwork}.
#' @returns A plot of the selected parameter or variable.  For \code{type='map'} and \code{'basic'}, the ggplot object is returned invisibly when \code{draw=TRUE} and visibly when \code{draw=FALSE}. If \code{type} is 'map' or 'basic' and \code{plot.param} was not estimated in the model fit, a message is shown and the note is returned invisibly as a character string.  
#' @author Candace Berrett and Adam Simpson
#' @examples
#' plot(out.sim, fine=25)
#' @export 
plot.bstfa <- function(x, ..., plot.param='beta', type='map', location=1, loadings=NULL, factor=1, draw=TRUE){
  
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
    m <- .map_spatial_param_impl(out, parameter=var.to.plot, loadings=loadings, type='mean', location=if(is.character(location)) location else NULL, ...)
    if(!draw) return(m)
    print(m)
    return(invisible(m))
  }

  if(type=="basic"){
    m <- .plot_spatial_param_impl(out, parameter=var.to.plot, loadings=loadings, type='mean', ...)
    if(!draw) return(m)
    print(m)
    return(invisible(m))
  }
  
  if(type=="location"){
    .plot_location_impl(out, location=location, ...)
  }
  
  if(type=="annual"){
    .plot_annual_impl(out, location=location, ...)
  }
  
  if(type=="factor"){
    dots <- list(...)
    if(is.null(dots$together)){dots$together <- TRUE}
    do.call(.plot_factor_impl, c(list(out, factor=factor), dots))
  }
  
  invisible(NULL)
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
  as.matrix(.predictBSTFA_impl(.bstfa_subset_draws(out, idx), type='all', pred.int=FALSE))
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
#' @returns A matrix or vector of predicted values.  See \code{predictBSTFA()}.  When the data contain missing observations, calling this function on all observed locations (the default \code{newdata=NULL}) with \code{pred.int=TRUE} also provides posterior draws for the missing entries.  These draws have the same posterior predictive distribution as the imputations stored in \code{y.missing} when fitting with \code{save.missing=TRUE}, so \code{predict()} can be used to impute missing values without storing \code{y.missing}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' predict(out.sim, newdata=1:2)
#' @export
predict.bstfa <- function(object, newdata=NULL, type='mean', ci.level=c(0.025, 0.975),
                          new_x=NULL, pred.int=FALSE, ...){

  .predictBSTFA_impl(out=object, location=newdata, type=type, ci.level=ci.level,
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
    if(param == "y.missing"){
      stop("'y.missing' is not stored for this model. It is stored only when save.missing = TRUE and the data contain missing values.")
    }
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


#' Print for 'bstfa' Objects
#'
#' This function prints a compact summary of a 'bstfa' object: its dimensions, the model components that were fit, the number of saved draws, and the posterior mean residual standard deviation. Use \code{summary()} for posterior summaries and \code{?bstfa-object} for the elements of the object.
#' @param x A bstfa object.
#' @param ... Additional arguments passed to or from other methods.  Not used.
#' @returns Invisibly, \code{x}.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' print(out.sim)
#' @export
print.bstfa <- function(x, ...){

  out <- x
  n.miss <- sum(out$missing)
  parts <- c(if(isTRUE(out$mean)) "mean",
             if(isTRUE(out$linear)) "linear trend",
             if(isTRUE(out$seasonal)) "seasonal",
             if(isTRUE(out$factors)) paste0(out$n.factors, " factors"))
  if(length(parts) == 0) parts <- "none"

  cat("BSTFA model fit\n")
  cat("  Locations:     ", out$n.locs, "\n", sep="")
  cat("  Time points:   ", out$n.times, "\n", sep="")
  cat("  Observations:  ", out$n.times*out$n.locs - n.miss, " observed, ", n.miss, " missing\n", sep="")
  cat("  Components:    ", paste(parts, collapse=", "), "\n", sep="")
  cat("  Spatial bases: ", out$spatial.style, " (", out$n.spatial.bases, ")\n", sep="")
  if(isTRUE(out$factors)){
    if(is.null(out$n.load.bases)){
      cat("  Loadings:      Gaussian process\n")
    }else{
      cat("  Loading bases: ", out$load.style, " (", out$n.load.bases, ")\n", sep="")
    }
  }
  sampling <- if(is.null(out$burn) || is.null(out$thin)) "" else paste0("; burn-in ", out$burn, ", thin ", out$thin)
  cat("  Saved draws:   ", out$draws, " (from ", out$iters, " iterations", sampling, ")\n", sep="")
  cat("  Residual SD:   ", format(sigma(out), digits=3), " (posterior mean)\n", sep="")

  invisible(x)

}


#' Model settings for 'bstfa' Objects
#'
#' This function returns the settings used to fit the model, such as its dimensions, which components were fit, the basis styles and numbers of bases, and the spatial frequencies. Settings that do not apply to the fit (for example, \code{n.load.bases} for \code{BSTFAfull()}) are omitted.
#' @param out A bstfa object.
#' @returns A named list of settings.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' str(get_settings(out.sim))
#' @export
get_settings <- function(out){

  keys <- c("n.times", "n.locs", "n.factors", "n.seasn.knots", "n.spatial.bases", "n.load.bases",
            "n.temp.bases", "freq.temp", "spatial.style", "load.style", "knot.levels", "freq.lon",
            "freq.lat", "latlon", "mean", "linear", "seasonal", "factors", "factors.fixed", "iters", "thin", "burn", "draws")
  settings <- out[intersect(keys, names(out))]
  settings[!vapply(settings, is.null, logical(1))]

}


#' Basis matrices for 'bstfa' Objects
#'
#' This function lists or returns the basis function matrices used to fit the model. Which matrices are available depends on the model options; for example, \code{QS} is only stored when factors are fit.
#' @param out A bstfa object.
#' @param which Name of one basis matrix to return. If \code{NULL} (default), the function returns the names of the matrices available for this fit.
#' @returns If \code{which} is \code{NULL}, a character vector of available names. Otherwise, the requested matrix.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' get_basis(out.sim)
#' dim(get_basis(out.sim, "newS"))
#' @export
get_basis <- function(out, which=NULL){

  available <- names(out$model.matrices)
  if(is.null(which)) return(available)
  if(length(which) != 1 || !which %in% available){
    stop(paste0("Basis '", paste(which, collapse=", "), "' is not available for this model fit. Available bases: ",
                paste(available, collapse=", "), "."))
  }
  out$model.matrices[[which]]

}


#' Coefficients for 'bstfa' Object
#'
#' This function provides the posterior mean values for main-effects coefficients. 
#' @param object A bstfa object.
#' @param ... Additional arguments passed to or from other methods.
#' @param include Character vector choosing what to return: \code{'main'} (default) for the spatial mean, slope, and seasonal coefficients; \code{'factors'} for the posterior mean factors; and \code{'loadings'} for the posterior mean factor loadings. Any combination may be given.
#' @returns A numeric vector for BSTFA model coefficients.  Names of the values are labeled using the station name then the parameter.
#' @author Candace Berrett and Adam Simpson
#' @examples
#' coef(out.sim)
#' @export 
coef.bstfa <- function(object, include = "main", ...){
  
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
  
  include <- match.arg(include, c("main", "factors", "loadings"), several.ok=TRUE)
  coefficients <- c(postm.mu, postm.beta, postm.xi)
  names(coefficients) <- df.names
  if(!"main" %in% include){coefficients <- NULL}

  st <- if(is.null(station.names)) seq_len(out$n.locs) else station.names
  if("factors" %in% include){
    if(isTRUE(out$factors)){
      f.means <- colMeans(get_draws(out, "F.tilde"))
      time.lab <- if(is.null(out$dates)) seq_len(out$n.times) else as.character(out$dates)
      f.names <- paste0("factor", rep(seq_len(out$n.factors), each=out$n.times), ".", rep(time.lab, out$n.factors))
      coefficients <- c(coefficients, stats::setNames(f.means, f.names))
    }else{
      message("Factors were not estimated in this model fit.")
    }
  }
  if("loadings" %in% include){
    if(isTRUE(out$factors)){
      l.means <- colMeans(get_draws(out, "Lambda.tilde"))
      l.names <- paste0(rep(st, each=out$n.factors), ".loading", rep(seq_len(out$n.factors), times=out$n.locs))
      coefficients <- c(coefficients, stats::setNames(l.means, l.names))
    }else{
      message("Loadings were not estimated in this model fit.")
    }
  }
  
  return(coefficients)
  
}
