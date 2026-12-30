# Warnings and Troubleshooting

## Warnings

| Message | Meaning |
|---|---|
| *possible convergence problem: optim gave code = 1* | BFGS reached its iteration limit in `arima()` (suppressed inside `auto_arima`, as R's `suppressWarnings()`). |
| *some AR parameters were fixed: setting transform_pars = false* | `fixed` contains AR coefficients, which cannot be transformed. |
| *Stepwise search was stopped early due to reaching the model number limit* | `nmodels` was reached; increase it or use `stepwise = false`. |
| *Unequally spaced values of '…' in group …; the series is treated as equally spaced.* | `gaps = "warn"` found gaps; use `gaps = "fill"` or `time_step`. |
| *Estimation failed for variable=…: …* | `on_error = "warn"`: the record keeps the message in `:error`. |

## Errors (`PanelAutoError`)

| Message | Cause and remedy |
|---|---|
| *No suitable ARIMA model found* | every model was rejected (roots, variances, failed fits); try `approximation = false`, other `max_*` or `d`/`D`. |
| *All data are missing*, *Not enough data to proceed* | the series is empty after removing missing values or differencing. |
| *xreg is rank deficient* | the regressors (with an intercept) are collinear. |
| *non-stationary AR part from CSS* | thrown by `arima` with `method = "CSS-ML"`; inside `auto_arima` the model is rejected. Use `method = "ML"` for a single fit. |
| *system is computationally singular* | the Hessian is singular; the model is over-parameterized. |
| *not enough observations* (`ets`) | the series is too short even for the fallback to `HoltWinters()`; restrict `model`. |
| *Nonseasonal data*, *Frequency too high*, *Forbidden model combination*, *Inappropriate model for data with negative or zero values* | invalid `model` for the data in `ets`. |
| *Each combination of dimension variables must identify a unique observation.* | duplicate keys in `panelauto`. |
| *… fall in the same period or between periods, so gaps = "fill" cannot place them on a grid.* | the time values are not on a grid of `time_step`. |
| *The models were dropped (keep_models = false).* | `panelauto_forecast` needs the models. |

**Speed.** The first call of a session compiles the package (time to first result). Seasonal series with large m are slow in exact ML, as in R; `approximation = true` speeds up the search.


## Limitations

- Only the default tests of `auto.arima()` (KPSS, seasonal strength) are implemented; Box–Cox transformations and parallel search are not.
- `ets`: a very short series (n ≤ #parameters + 4) and a constant series get the model of `HoltWinters()`, as in R; it has no likelihood, so its criteria are `NaN` and `fit[:holtwinters]` is `true` (other models do not have this key). If a seasonal model is given for less than two periods, R returns a model without values, and the port falls back to a model without a season. Fixed smoothing parameters and optimization criteria other than the likelihood are not available; models with a multiplicative trend, or with an additive error and a multiplicative season, have point forecasts only.
- `auto_arima` in seasonal models of incomplete series: R's optimizer may stop on rounding errors, and a candidate is then rejected. In a test of 109 short, constant and incomplete series, R selected another model in one; it also changed its own selection there when the data were multiplied by 1 + 10⁻¹³.
- `ets` without a trend but with a season: the admissibility test of R's `ets()` compares a root that is exactly 1 with 1 + 10⁻¹⁰ but computes it to about 10⁻¹⁰ only, so that R rejects some admissible parameters near the lower bounds of α and γ by rounding. The port computes the roots more precisely, and its Nelder–Mead path can then end at another point. In a test of 138 seasonal series, the AICc differed in 12 (by less than 0.5%, in 10 of them in favor of the port), the forecasts by less than 0.2%, and one selected model. With many missing values at the start, the likelihood of a model with multiplicative errors can grow without limit, and the selected model then depends on rounding, in R too.
- `panelauto` estimates the panels sequentially (R's `parallel_panels` is not available; `progress = true` reports the groups) and measures time in the units of the time dimension; the time of a forecast is the last time plus multiples of the step, also with gaps (rpanelauto 1.1.0 counts from the first observation then).
