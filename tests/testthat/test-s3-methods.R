test_that("S3 methods are registered for bstfa objects", {
  expected <- c("coef", "deviance", "fitted", "logLik", "nobs", "plot", "predict",
                "print", "residuals", "sigma", "simulate", "summary")
  registered <- as.character(methods(class = "bstfa"))
  expect_true(all(paste0(expected, ".bstfa") %in% registered))
})

test_that("fitted() matches the posterior mean from predictBSTFA()", {
  fit <- fitted(out.sim)
  expect_equal(dim(fit), c(out.sim$n.times, out.sim$n.locs))
  expect_equal(c(unname(fit)), unname(BSTFA:::.predictBSTFA_impl(out.sim, type = "mean")))
})

test_that("residuals() are observed minus fitted and NA where missing", {
  res <- residuals(out.sim)
  expect_equal(dim(res), c(out.sim$n.times, out.sim$n.locs))
  expect_equal(unname(res), unname(out.sim$ymat - fitted(out.sim)))

  out.miss <- out.sim
  out.miss$missing[1] <- TRUE
  res.miss <- residuals(out.miss)
  expect_true(is.na(res.miss[1, 1]))
  expect_equal(sum(is.na(res.miss)), sum(is.na(residuals(out.sim))) + 1)
})

test_that("sigma() is the posterior mean residual SD", {
  expect_equal(sigma(out.sim), mean(sqrt(as.numeric(out.sim$sig2))))
})

test_that("logLik() matches a direct calculation over all draws", {
  ll <- logLik(out.sim)
  expect_s3_class(ll, "logLik")
  expect_true(is.na(attr(ll, "df")))
  expect_equal(attr(ll, "nobs"), nobs(out.sim))

  obs <- !out.sim$missing
  y <- as.numeric(out.sim$y)[obs]
  mu <- as.matrix(BSTFA:::.predictBSTFA_impl(out.sim, type = "all", pred.int = FALSE))[obs, ]
  sig <- sqrt(as.numeric(out.sim$sig2))
  ll.manual <- mean(colSums(dnorm(y - mu, 0, rep(sig, each = length(y)), log = TRUE)))
  expect_equal(as.numeric(ll), ll.manual)
})

test_that("deviance() is -2 times logLik() and nobs() counts observed values", {
  expect_equal(deviance(out.sim), -2 * as.numeric(logLik(out.sim)))
  expect_equal(nobs(out.sim), sum(!out.sim$missing))
})

test_that("predict() passes through to predictBSTFA()", {
  expect_equal(predict(out.sim), BSTFA:::.predictBSTFA_impl(out.sim))
  expect_equal(predict(out.sim, newdata = 1:2), BSTFA:::.predictBSTFA_impl(out.sim, location = 1:2))
})

test_that("simulate() returns reproducible data frames of the right shape", {
  s1 <- simulate(out.sim, nsim = 3, seed = 6319)
  s2 <- simulate(out.sim, nsim = 3, seed = 6319)
  expect_equal(s1, s2)
  expect_s3_class(s1, "data.frame")
  expect_equal(dim(s1), c(out.sim$n.times * out.sim$n.locs, 3))
  expect_equal(names(s1), c("sim_1", "sim_2", "sim_3"))
})
