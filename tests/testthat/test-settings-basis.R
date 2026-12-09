small_data <- function(){
  set.seed(5271)
  Y <- out.sim$ymat[1:30, 1:10]
  Y[sample(length(Y), 40)] <- NA
  list(ymat = Y, dates = out.sim$dates[1:30], coords = out.sim$coords[1:10, ])
}

fit_small <- function(..., fitter = BSTFA){
  do.call(fitter, c(small_data(), list(iters = 40, n.factors = 2, verbose = FALSE), list(...)))
}

test_that("get_settings() reports the configuration of the fit", {
  s <- get_settings(out.sim)
  expect_equal(s$n.locs, out.sim$n.locs)
  expect_equal(s$spatial.style, "eigen")
  expect_equal(s$n.load.bases, 4)
  expect_equal(s$freq.lon, out.sim$freq.lon)
  expect_false(any(vapply(s, is.null, logical(1))))
})

test_that("get_settings() omits settings that do not apply to BSTFAfull", {
  s <- get_settings(fit_small(fitter = BSTFAfull))
  expect_false("n.load.bases" %in% names(s))
  expect_equal(s$spatial.style, "grid")
  expect_true(s$factors)
})

test_that("get_basis() lists and returns the basis matrices", {
  expect_true(all(c("newS", "linear.Tsub", "seasonal.bs.basis") %in% get_basis(out.sim)))
  expect_identical(get_basis(out.sim, "newS"), out.sim$model.matrices$newS)
  expect_error(get_basis(out.sim, "not_a_basis"), "not available")
  expect_error(get_basis(out.sim, c("newS", "QS")), "not available")
})

test_that("get_basis() reports bases that were not used in the fit", {
  fit <- fit_small(factors = FALSE)
  expect_false("QS" %in% get_basis(fit))
  expect_error(get_basis(fit, "QS"), "not available")
  expect_true("newS" %in% get_basis(fit_small(fitter = BSTFAfull)))
})
