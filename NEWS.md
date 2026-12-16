# BSTFA 0.2.0

## New features

* S3 methods for 'bstfa' objects: `fitted()`, `residuals()`, `sigma()`, `logLik()`, `deviance()`, `nobs()`, `predict()`, and `simulate()`.
* Accessors for 'bstfa' objects: `get_draws()`, `get_loadings()`, `get_factors()`, and `get_data()`, `get_settings()`, and `get_basis()`, so users need not access internal slots directly.
* `coef()` takes an `include` argument, so factor and loading estimates can be returned with the main coefficients.
* `print()` for 'bstfa' objects gives a compact summary. The element descriptions moved to the new `?bstfa-object` help topic.
* Package help page: `?BSTFA-package`.
* The vignette uses the `plot()` and `predict()` methods.
* The vignette is now an HTML document (built with `bookdown::html_vignette2`) rather than a PDF.

## Deprecations

* `predictBSTFA()` is deprecated; use `predict()`.
* `plot_location()`, `plot_annual()`, `plot_spatial_param()`, `map_spatial_param()`, and `plot_factor()` are deprecated; use `plot()` with the matching `type`.

## Bug fixes


## Other changes

* `save.missing` now defaults to `FALSE` in `BSTFA()` and `BSTFAfull()`, so draws of the missing observations are no longer stored by default. `predict(..., pred.int=TRUE)` provides posterior predictive draws for the missing entries, which can be used to impute them.

* `map_spatial_param()` (and `plot(type = "map")`) defaults to `fine = 25` instead of 100, decreasing the interpolation grid and plot objects.
* `plot(type = "map")` stores only the map polygons near the plotting window in the returned ggplot object, so saved maps no longer embed the full world map.
* `plot(type = "map", map = TRUE)` errors with a helpful message, suggesting close matches, when the region name is not in the map database (e.g. `'UT'` instead of `'utah'`). Previously the error surfaced deep inside `seq()`.
* Progress output during fitting uses `message()` instead of `cat()`, so it can be silenced with `suppressMessages()`.
* Examples no longer use `attach()`.
* Runtime guidance added to the `BSTFA()` help page.
* The vignette loads the installed package with `library(BSTFA)` rather than `devtools::load_all()`.
