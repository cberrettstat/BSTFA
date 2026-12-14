test_that("plot(type = 'map') returns a ggplot without drawing when draw = FALSE", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  m <- plot(out.sim, type = "map", plot.param = "beta", fine = 10, draw = FALSE)
  expect_s3_class(m, "ggplot")
})

test_that("plot(type = 'basic') returns a ggplot without drawing when draw = FALSE", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  m <- plot(out.sim, type = "basic", plot.param = "lambda", loadings = 1, draw = FALSE)
  expect_s3_class(m, "ggplot")
})

test_that("plot(type = 'map') draws and returns the ggplot invisibly by default", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_invisible(m <- plot(out.sim, type = "map", plot.param = "beta", fine = 10))
  expect_s3_class(m, "ggplot")
})

test_that("draw = FALSE does not produce graphics output", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  before <- grDevices::dev.cur()
  invisible(plot(out.sim, type = "map", plot.param = "beta", fine = 10, draw = FALSE))
  expect_equal(grDevices::dev.cur(), before)
})
