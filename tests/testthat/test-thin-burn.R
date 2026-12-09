small_data <- function(){
  set.seed(8042)
  Y <- out.sim$ymat[1:30, 1:10]
  Y[sample(length(Y), 40)] <- NA
  list(ymat = Y, dates = out.sim$dates[1:30], coords = out.sim$coords[1:10, ])
}

test_that("saved draws follow burn-in and thinning for BSTFA()", {
  fit <- do.call(BSTFA, c(small_data(), list(iters = 40, burn = 10, thin = 2, n.factors = 2, verbose = FALSE)))
  expect_equal(fit$burn, 10)
  expect_equal(fit$thin, 2)
  expect_equal(fit$draws, floor((40 - 10) / 2))
  expect_equal(nrow(get_draws(fit, "beta")), fit$draws)
  expect_equal(get_settings(fit)$thin, 2)
  expect_true(any(grepl("burn-in 10, thin 2", capture.output(print(fit)))))
})

test_that("saved draws follow burn-in and thinning for BSTFAfull()", {
  fit <- do.call(BSTFAfull, c(small_data(), list(iters = 40, burn = 10, thin = 3, n.factors = 2, verbose = FALSE)))
  expect_equal(fit$draws, floor((40 - 10) / 3))
  expect_equal(nrow(get_draws(fit, "F.tilde")), fit$draws)
})

test_that("default burn-in and thinning are used when not specified", {
  fit <- do.call(BSTFA, c(small_data(), list(iters = 40, n.factors = 2, verbose = FALSE)))
  expect_equal(fit$burn, 20)
  expect_equal(fit$thin, 1)
  expect_equal(fit$draws, 20)
})

test_that("the out.sim data set records its burn-in and thinning", {
  expect_equal(out.sim$iters, 1000)
  expect_equal(out.sim$burn, 500)
  expect_equal(out.sim$thin, 2)
  expect_equal(out.sim$draws, 250)
})

test_that("print() omits burn-in and thinning for objects saved without them", {
  out.old <- out.sim
  out.old$burn <- NULL
  out.old$thin <- NULL
  expect_true(any(grepl("Saved draws:.*from 1000 iterations\\)$", capture.output(print(out.old)))))
})
