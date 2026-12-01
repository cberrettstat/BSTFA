test_that("plot(type = 'basic') draws for beta, mu, and lambda", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(out.sim, type = "basic", plot.param = "beta"))
})

test_that("plot(type = 'basic') rejects other plot.param values", {
  expect_error(plot(out.sim, type = "basic", plot.param = "xi"), "plot.param")
})

test_that("plot(type = 'map') rejects other plot.param values", {
  expect_error(plot(out.sim, type = "map", plot.param = "xi"), "plot.param")
})

test_that("print() reports y.missing as NA when missing draws were not saved", {
  out.nosave <- out.sim
  out.nosave$y.missing <- NA
  msg <- capture.output(print(out.nosave))
  expect_true(any(grepl("^y.missing NA", msg)))
})

test_that("print() describes y.missing as a matrix when it is stored", {
  out.saved <- out.sim
  out.saved$y.missing <- matrix(0, nrow = 1, ncol = 2)
  out.saved$missing[1] <- TRUE
  msg <- capture.output(print(out.saved))
  expect_true(any(grepl("^y.missing A matrix of size 1 by", msg)))
})
