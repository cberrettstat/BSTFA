test_that("coef() default output is unchanged", {
  cf <- coef(out.sim)
  expect_length(cf, out.sim$n.locs + out.sim$n.seasn.knots * out.sim$n.locs)
  expect_false(any(grepl("factor|loading", names(cf))))
  expect_equal(coef(out.sim, include = "main"), cf)
})

test_that("coef(include = 'factors') returns posterior mean factors", {
  cf <- coef(out.sim, include = "factors")
  expect_length(cf, out.sim$n.times * out.sim$n.factors)
  expect_equal(unname(cf), unname(colMeans(as.matrix(out.sim$F.tilde))))
  expect_equal(names(cf)[1], paste0("factor1.", as.character(out.sim$dates)[1]))
})

test_that("coef(include = 'loadings') returns posterior mean loadings", {
  cf <- coef(out.sim, include = "loadings")
  expect_length(cf, out.sim$n.locs * out.sim$n.factors)
  expect_equal(unname(cf), unname(colMeans(as.matrix(out.sim$Lambda.tilde))))
  expect_match(names(cf)[1], "\\.loading1$")
})

test_that("coef() combines components and rejects unknown options", {
  cf <- coef(out.sim, include = c("main", "factors", "loadings"))
  expect_length(cf, length(coef(out.sim)) + out.sim$n.times * out.sim$n.factors + out.sim$n.locs * out.sim$n.factors)
  expect_error(coef(out.sim, include = "slopes"))
})

test_that("print() gives a compact summary and returns its input invisibly", {
  msg <- capture.output(print(out.sim))
  expect_true(any(grepl("^BSTFA model fit", msg)))
  expect_true(any(grepl("Locations:", msg)))
  expect_true(any(grepl("Saved draws:", msg)))
  expect_true(any(grepl("Loading bases:", msg)))
  expect_false(any(grepl("containing posterior draws", msg)))
  expect_invisible(print(out.sim))
})

test_that("BSTFA() reports progress with messages, which can be silenced", {
  args <- list(ymat = out.sim$ymat[1:30, 1:10], dates = out.sim$dates[1:30],
               coords = out.sim$coords[1:10, ], iters = 20, save.missing = FALSE, n.factors = 2)
  expect_message(do.call(BSTFA, c(args, verbose = TRUE)), "Finished MCMC Sampling")
  expect_no_message(do.call(BSTFA, c(args, verbose = FALSE)))
})

test_that("deprecated functions warn and point to their replacements", {
  lifecycle::expect_deprecated(predictBSTFA(out.sim, location = 1))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  lifecycle::expect_deprecated(plot_location(out.sim, location = 1))
})

test_that("plot() passes plotting options through to the underlying function", {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_no_error(plot(out.sim, type = "annual", location = 1, years = "one"))
  expect_no_error(plot(out.sim, type = "factor", together = FALSE, include.legend = FALSE, factor = 1))
})
