test_that("get_draws() returns stored draws and errors on bad input", {
  expect_identical(get_draws(out.sim, "beta"), out.sim$beta)
  expect_error(get_draws(out.sim, "not_a_parameter"))

  out.nf <- out.sim
  out.nf$F.tilde <- NA
  expect_error(get_draws(out.nf, "F.tilde"), "not estimated")
})

test_that("get_loadings() maps columns to locations and factors", {
  nf <- out.sim$n.factors
  nl <- out.sim$n.locs
  lam <- as.matrix(out.sim$Lambda.tilde)

  sub <- get_loadings(out.sim, factor = 2, summarize = FALSE)
  expect_equal(dim(sub), c(nrow(lam), nl))
  expect_equal(as.numeric(sub[, 3]), lam[, (3 - 1) * nf + 2])

  tbl <- get_loadings(out.sim)
  expect_equal(nrow(tbl), nl * nf)
  expect_equal(tbl$factor, rep(seq_len(nf), each = nl))
  idx <- (rep(seq_len(nl), times = nf) - 1) * nf + rep(seq_len(nf), each = nl)
  expect_equal(tbl$mean, unname(colMeans(lam)[idx]))
  expect_true(all(tbl$lower <= tbl$mean & tbl$mean <= tbl$upper))
})

test_that("get_factors() maps columns to time points and factors", {
  nt <- out.sim$n.times
  nf <- out.sim$n.factors
  ft <- as.matrix(out.sim$F.tilde)

  sub <- get_factors(out.sim, factor = 1, summarize = FALSE)
  expect_equal(dim(sub), c(nrow(ft), nt))
  expect_equal(as.numeric(sub[, 5]), ft[, 5])

  tbl <- get_factors(out.sim)
  expect_equal(nrow(tbl), nt * nf)
  expect_equal(tbl$factor, rep(seq_len(nf), each = nt))
  idx <- (rep(seq_len(nf), each = nt) - 1) * nt + rep(seq_len(nt), times = nf)
  expect_equal(tbl$mean, unname(colMeans(ft)[idx]))
})

test_that("get_data() returns observed values with NA for missing entries", {
  d <- get_data(out.sim)
  expect_equal(dim(d$y), c(out.sim$n.times, out.sim$n.locs))
  expect_equal(sum(is.na(d$y)), sum(out.sim$missing))
  expect_equal(d$n.draws, out.sim$draws)
})
