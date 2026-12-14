test_that("invalid region names give a clear error with a suggestion", {
  expect_snapshot(plot(out.sim, type = "map", map = TRUE, state = TRUE,
                       location = "UT", fine = 10), error = TRUE)
  expect_snapshot(plot(out.sim, type = "map", map = TRUE, state = TRUE,
                       location = "Utah", fine = 10), error = TRUE)
  expect_snapshot(plot(out.sim, type = "map", map = TRUE, state = TRUE,
                       location = "nabraska", fine = 10), error = TRUE)
})

test_that("missing region name gives a clear error", {
  expect_snapshot(plot(out.sim, type = "map", map = TRUE, state = TRUE,
                       fine = 10), error = TRUE)
})

test_that("a valid state name still produces a map", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  m <- plot(out.sim, type = "map", map = TRUE, state = TRUE,
            location = "utah", fine = 10, draw = FALSE)
  expect_s3_class(m, "ggplot")
})
