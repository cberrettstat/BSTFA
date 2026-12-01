test_that("plot() gives a note when the mean component was not fit", {
  # out.sim was fit with mean = FALSE
  note <- NULL
  expect_message(note <- plot(out.sim, type = "map", plot.param = "mu"),
                 "not available in this model fit")
  expect_match(note, "Parameter 'mu' is not available")
  expect_match(note, "mean = FALSE", fixed = TRUE)
})

test_that("plot() gives a note for a missing linear or factor component", {
  out.nl <- out.sim
  out.nl$linear <- FALSE
  expect_message(plot(out.nl, type = "basic", plot.param = "beta"), "linear = FALSE")

  out.nf <- out.sim
  out.nf$factors <- FALSE
  expect_message(plot(out.nf, type = "map", plot.param = "lambda"), "factors = FALSE")
})

test_that("plot() still validates plot.param before checking availability", {
  expect_error(plot(out.sim, type = "map", plot.param = "xi"), "plot.param")
})
