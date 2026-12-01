small_data <- function(){
  set.seed(3917)
  Y <- out.sim$ymat[1:30, 1:10]
  Y[sample(length(Y), 40)] <- NA
  list(ymat = Y, dates = out.sim$dates[1:30], coords = out.sim$coords[1:10, ])
}

fit_small <- function(..., fitter = BSTFA){
  do.call(fitter, c(small_data(), list(iters = 40, n.factors = 2, verbose = FALSE), list(...)))
}

expect_methods_work <- function(fit){
  nt <- fit$n.times
  nl <- fit$n.locs
  expect_s3_class(fit, "bstfa")
  expect_true(is.finite(sigma(fit)))
  expect_equal(dim(fitted(fit)), c(nt, nl))
  expect_equal(dim(residuals(fit)), c(nt, nl))
  expect_true(is.finite(as.numeric(logLik(fit))))
  expect_length(predict(fit), nt * nl)
  expect_equal(dim(simulate(fit, nsim = 2, seed = 1)), c(nt * nl, 2))
  expect_s3_class(summary(fit), "data.frame")
  expect_output(print(fit), "BSTFA model fit")
  expect_equal(nrow(get_data(fit)$y), nt)
}

test_that("default BSTFA fit supports all methods and accessors", {
  fit <- fit_small()
  expect_methods_work(fit)
  expect_equal(dim(get_draws(fit, "beta")), c(fit$draws, fit$n.locs))
  expect_equal(ncol(get_loadings(fit, summarize = FALSE)), fit$n.locs * fit$n.factors)
})

test_that("mean = TRUE fit supports all methods and accessors", {
  fit <- fit_small(mean = TRUE)
  expect_methods_work(fit)
  expect_equal(ncol(get_draws(fit, "mu")), fit$n.locs)
})

test_that("linear = FALSE fit supports all methods; slope accessors report not estimated", {
  fit <- fit_small(linear = FALSE)
  expect_methods_work(fit)
  expect_error(get_draws(fit, "beta"), "not estimated")
  expect_error(get_draws(fit, "alpha.beta"), "not estimated")
})

test_that("seasonal = FALSE fit supports all methods; seasonal accessors report not estimated", {
  fit <- fit_small(seasonal = FALSE)
  expect_methods_work(fit)
  expect_error(get_draws(fit, "xi"), "not estimated")
})

test_that("factors = FALSE fit supports all methods; factor accessors report not estimated", {
  fit <- fit_small(factors = FALSE)
  expect_methods_work(fit)
  expect_error(get_factors(fit), "not estimated")
  expect_error(get_loadings(fit), "not estimated")
  expect_message(coef(fit, include = "factors"), "Factors were not estimated")
})

test_that("save.missing = FALSE fit supports all methods; y.missing reports not stored", {
  fit <- fit_small(save.missing = FALSE)
  expect_methods_work(fit)
  expect_error(get_draws(fit, "y.missing"), "not stored")
})

test_that("tps basis fit supports all methods", {
  fit <- fit_small(spatial.style = "tps", load.style = "tps", n.spatial.bases = 9, n.load.bases = 4)
  expect_methods_work(fit)
})

test_that("grid basis fit supports all methods", {
  fit <- fit_small(spatial.style = "grid", load.style = "grid", knot.levels = 1)
  expect_methods_work(fit)
})

test_that("great-circle distance fit supports all methods", {
  fit <- fit_small(latlon = TRUE)
  expect_methods_work(fit)
})

test_that("fit with a covariate supports all methods", {
  fit <- fit_small(x = matrix(seq(-1, 1, length.out = 10), ncol = 1))
  expect_methods_work(fit)
})

test_that("save.time = TRUE fit supports all methods", {
  fit <- fit_small(save.time = TRUE)
  expect_methods_work(fit)
})

test_that("BSTFAfull fit supports all methods and stores loadings as a matrix", {
  fit <- fit_small(fitter = BSTFAfull)
  expect_methods_work(fit)
  expect_true(is.matrix(get_draws(fit, "Lambda.tilde")))
  expect_equal(ncol(get_draws(fit, "Lambda.tilde")), fit$n.locs * fit$n.factors)
  expect_equal(ncol(get_draws(fit, "F.tilde")), fit$n.times * fit$n.factors)
  expect_output(print(fit), "Gaussian process")
})

test_that("BSTFAfull fit with linear = FALSE supports all methods", {
  fit <- fit_small(fitter = BSTFAfull, linear = FALSE, seasonal = FALSE)
  expect_methods_work(fit)
  expect_error(get_draws(fit, "beta"), "not estimated")
})
