test_that("plot(type = 'basic') draws for beta", {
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

test_that("print() reports observation counts and the posterior residual SD", {
  out.miss <- out.sim
  out.miss$missing[1:2] <- TRUE
  msg <- capture.output(print(out.miss))
  expect_true(any(grepl("2 missing", msg)))
  expect_true(any(grepl("Residual SD", msg)))
})
