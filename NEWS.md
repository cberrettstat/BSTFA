# BSTFA 0.2.0

* Added S3 methods for 'bstfa' objects: `fitted()`, `residuals()`, `sigma()`, `logLik()`, `deviance()`, `nobs()`, `predict()`, and `simulate()`.
* `plot.bstfa()` now draws the plot for `type = "map"` and `type = "basic"`. Previously the plot was created and discarded, so `plot(out.sim, fine = 25)` produced no output.
