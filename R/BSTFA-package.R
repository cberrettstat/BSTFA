#' BSTFA: Bayesian Spatio-Temporal Factor Analysis
#'
#' Fits Bayesian spatio-temporal factor analysis models to data observed at many locations over time. The package provides posterior summaries, interpolation, plotting, and convergence diagnostics.
#'
#' Typical workflow:
#'
#' 1. Fit a model with [BSTFA()] (faster, basis-function model) or [BSTFAfull()] (slower, Gaussian process model).
#' 2. Inspect the fit with `print()`, `summary()`, and `coef()`.
#' 3. Plot results with `plot()`, using `type` to choose a map, basic, location, annual, or factor plot.
#' 4. Predict with `predict()` and simulate with `simulate()`.
#' 5. Extract posterior draws with `get_draws()`, `get_loadings()`, `get_factors()`, and `get_data()`, `get_settings()`, and `get_basis()`.
#' 6. Check convergence with `plot_trace()` and `convergence_diag()`.
#'
#' See `vignette("BSTFA")` for a worked example, and `?bstfa-object` for the elements of a fitted object.
#'
#' @keywords internal
"_PACKAGE"
