# Creates the out.sim example data set and saves it to data/out.sim.rda.
# Run from the package root. Requires BSTFA, fda, mgcv, and lubridate.
library(BSTFA)

# Simulated data on a 20 by 20 grid, observed every 14 days for three years
set.seed(127)
nT <- round(365.25 * 3) - 1
dates <- as.Date("2001-01-01") + 1:nT
dates <- dates[seq(1, nT, by = 14)]
nT <- length(dates)
doy <- lubridate::yday(dates)
nx <- 20
ny <- 20
coords <- expand.grid(seq(0, 1, length = nx), seq(0, 1, length = ny))

# Spatial basis
distmat <- as.matrix(dist(coords))
cormat <- exp(-distmat / 5)
eigvec <- eigen(cormat)$vectors[, 1:5]

# Temporal and seasonal bases, centered at each time point
tempb <- fda::fourier(1:nT, nbasis = floor(nT / 10))[, -1]
for (i in 1:nT) tempb[i, ] <- tempb[i, ] - mean(tempb[i, ])
knots <- seq(1, 366, length = 7 + 1)
bs.basis <- mgcv::cSplineDes(doy, knots)
for (i in 1:dim(bs.basis)[1]) bs.basis[i, ] <- bs.basis[i, ] - mean(bs.basis[i, ])

# Linear trend (slope)
set.seed(75)
alphabeta <- rnorm(dim(eigvec)[2])
slope <- eigvec %*% alphabeta / 168
slope <- slope + abs(min(slope))
TT <- (-.5 * nT + .5):(.5 * nT - .5)
linear <- matrix(0, ncol = nx * ny, nrow = nT)
for (i in 1:(nx * ny)) linear[, i] <- TT * slope[i]

# Seasonal component
set.seed(31)
xi <- matrix(0, nrow = nx * ny, ncol = dim(bs.basis)[2])
alphaxi <- matrix(rnorm(dim(eigvec)[2] * dim(bs.basis)[2]), nrow = dim(eigvec)[2])
for (i in 1:dim(bs.basis)[2]) xi[, i] <- eigvec %*% alphaxi[, i]
season <- bs.basis %*% t(xi)

# Four factors and their loadings
set.seed(63)
alphaT <- matrix(rnorm(dim(tempb)[2] * 4), ncol = 4)
factors <- matrix(0, nrow = nT, ncol = 4)
for (i in 1:4) factors[, i] <- tempb %*% alphaT[, i] / 12
for (i in 1:4) factors[, i] <- factors[, i] - mean(factors[, i])

set.seed(42)
fixed.factors <- c(181, 10, 391, 220)
loads <- matrix(0, nrow = nx * ny, ncol = 4)
loads[, 1] <- rev(rep(c(rep(0, nx / 2), seq(0, 1, length = nx / 2)), by = ny) + rnorm(nx * ny, 0, .01))
loads[, 4] <- rep(c(rep(0, nx / 2), seq(0, 1, length = nx / 2)), by = ny) + rnorm(nx * ny, 0, .01)
loads[, 2] <- rev(rep(c(rep(0, nx / 2), seq(0, 1, length = nx / 2)), each = ny) + rnorm(nx * ny, 0, .01))
loads[, 3] <- (rep(c(rep(0, nx / 2), seq(0, 1, length = nx / 2)), each = ny) + rnorm(nx * ny, 0, .01))
loads[fixed.factors, ] <- diag(1, 4)
BS <- kronecker(diag(1, 4), eigvec)
alphaS <- solve(t(BS) %*% BS) %*% t(BS) %*% c(loads)
loads <- matrix(BS %*% alphaS, ncol = 4, byrow = F) + rnorm(nx * ny * 4, 0, .03)
loads[fixed.factors, ] <- diag(1, 4)
fa <- factors %*% t(loads)

# Residuals and the observed data
set.seed(128)
resid <- matrix(rnorm(nT * nx * ny, 0, .005), nrow = nT, ncol = nx * ny)
y <- linear + season + fa + resid

# Sample 70 locations to fit the model
set.seed(7)
n.locs <- 70
train <- sample(1:(nx * ny), n.locs, replace = F)
ymat <- y[, train]
coordsmat <- coords[train, ]

# Fit the model
set.seed(173)
out.sim <- BSTFA(ymat = ymat, dates = dates, coords = coordsmat[, 1:2],
                 iters = 1000, thin = 2, save.missing = FALSE,
                 factors.fixed = c(33, 31, 7, 49), verbose = FALSE)

save(out.sim, file = "data/out.sim.rda", compress = "xz")
