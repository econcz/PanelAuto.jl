# User Reference

The docstrings of the functions (`?auto_arima` in the REPL) describe their arguments and results; this section summarizes them. Results are `ArimaFit` and `EtsFit` objects, which wrap a `Dict{Symbol, Any}` (`fit[:coef]`, also `fit.coef`).

## Automatic ARIMA: `auto_arima`

```julia
auto_arima(y; m = 1, d = nothing, D = nothing, max_p = 5, max_q = 5,
           max_P = 2, max_Q = 2, max_order = 5, max_d = 2, max_D = 1,
           start_p = 2, start_q = 2, start_P = 1, start_Q = 1,
           stationary = false, seasonal = true, ic = "aicc",
           stepwise = true, nmodels = 94, trace = false,
           approximation = nothing, method = nothing, truncate = nothing,
           xreg = nothing, xreg_names = nothing, allowdrift = true,
           allowmean = true) -> ArimaFit
```

Finds the best ARIMA model of a time series, as `auto.arima()` of the R package forecast.

**Parameters:**
`y` : *AbstractVector*<br>
the time series; missing values as `NaN` (leading missing values are dropped).

`m` : *Int*, default = *1*<br>
the seasonal period (R's `frequency()`); 1 for non-seasonal data. Non-integer periods are rounded.

`d`, `D` : *Int* or *nothing*, default = *nothing*<br>
fixed orders of regular and seasonal differencing; estimated by `ndiffs()` and `nsdiffs()` if *nothing*.

`max_p`, `max_q`, `max_P`, `max_Q` : *Int*, defaults = *5, 5, 2, 2*<br>
largest orders searched (further limited by n/3, n/(3m) and, in seasonal models, by m − 1).

`max_order` : *Int*, default = *5*<br>
largest p + q + P + Q of the bulk search (`stepwise = false`).

`max_d`, `max_D` : *Int*, defaults = *2, 1*<br>
largest numbers of differences.

`start_p`, `start_q`, `start_P`, `start_Q` : *Int*, defaults = *2, 2, 1, 1*<br>
orders of the first model of the stepwise search.

`stationary` : *Bool*, default = *false*<br>
restrict the search to stationary models (d = D = 0).

`seasonal` : *Bool*, default = *true*<br>
allow seasonal models (if *false*, m is treated as 1).

`ic` : *String*, default = *"aicc"*<br>
selection criterion: *"aicc"*, *"aic"* or *"bic"* (AIC for n ≤ 3).

`stepwise` : *Bool*, default = *true*<br>
the stepwise search of Hyndman and Khandakar (2008); *false* fits all models up to `max_order`.

`nmodels` : *Int*, default = *94*<br>
maximum number of models of the stepwise search.

`trace` : *Bool*, default = *false*<br>
print every model and its criterion (Inf for a rejected model), as R does.

`approximation` : *Bool* or *nothing*, default = *nothing*<br>
select with CSS criteria and refit the best models by ML; by default *true* if n > 150 or m > 12.

`method` : *String* or *nothing*, default = *nothing*<br>
fitting method of all models: *"CSS-ML"*, *"ML"* or *"CSS"*; by default CSS-ML (CSS with the approximation).

`truncate` : *Int* or *nothing*, default = *nothing*<br>
with the approximation, use only the last `truncate` observations, as R; the forecasts continue the truncated series (in models with a drift, `forecast()` in R counts the time from the full series).

`xreg` : *Matrix* or *nothing*, default = *nothing*<br>
regressors (n × k) of a regression with ARIMA errors; constant columns are ignored for the choice of the differences, and a rank-deficient matrix raises an error.

`xreg_names` : *Vector{String}* or *nothing*, default = *nothing*<br>
names of the regressors (default *"xreg"*, *"xreg1"*, …).

`allowdrift`, `allowmean` : *Bool*, default = *true*<br>
allow a drift (d + D = 1) or a mean (d + D = 0).

**Returns:**
*ArimaFit*: the best model, see below. Throws `PanelAutoError` if no model can be fitted.

## Fixed Orders: `arima`

```julia
arima(x; order = (0, 0, 0), seasonal = (0, 0, 0), period = 1,
      xreg = nothing, include_mean = true, transform_pars = true,
      fixed = nothing, init = nothing, method = "CSS-ML", n_cond = nothing,
      kappa = 1e6, xreg_names = nothing) -> ArimaFit
```

Fits an ARIMA(p,d,q)(P,D,Q)[period] model as R's `stats::arima()`.

**Parameters:**
`x` : *AbstractVector*<br>
the time series; missing values as `NaN` (they force *"ML"*).

`order`, `seasonal` : *Tuple* of 3 *Int*<br>
(p, d, q) and (P, D, Q).

`period` : *Int*, default = *1*<br>
the seasonal period.

`xreg` : *Matrix* or *nothing*<br>
regressors; with more than one column, they are rotated by their SVD for the fit (as R does).

`include_mean` : *Bool*, default = *true*<br>
an intercept if the model is not differenced.

`transform_pars` : *Bool*, default = *true*<br>
optimize the AR parameters on the stationary scale.

`fixed` : *Matrix* or *nothing*<br>
fixed values of the coefficients (`NaN` = estimated), in the order ar, ma, sar, sma, intercept, xreg.

`init` : *Matrix* or *nothing*<br>
starting values (`NaN` = default).

`method` : *String*, default = *"CSS-ML"*<br>
*"CSS-ML"*, *"ML"* or *"CSS"*.

`n_cond` : *Int* or *nothing*<br>
initial observations ignored by CSS (at least p + mP).

`kappa` : *Float64*, default = *1e6*<br>
prior variance of the diffuse states of the differences.

**Returns:**
*ArimaFit* with the keys `coef`, `coef_names`, `sigma2`, `var_coef`, `mask` (estimated coefficients), `loglik`, `aic` (NaN for CSS), `arma` = [p, q, P, Q, m, d, D], `residuals` (standardized innovations), `code` (0 if `optim` converged), `n_cond`, `nobs` (observations used), `model` (the state space form: `phi`, `theta`, `Delta`, `Z`, `a`, `P`, `T`, `V`, `h`, `Pn`) and `method`. After `auto_arima()`, also `aic`, `aicc`, `bic`, `constant`, `xreg`, `xreg_names`, `x` (the series), `fitted` (x − residuals), `m` and `ic_name`.

## Forecasts: `forecast_arima` and `forecast_ets`

```julia
forecast_arima(fit, h = 10; level = [80, 95], xreg = nothing) -> NamedTuple
forecast_ets(fit, h = 10; level = [80, 95]) -> NamedTuple
```

**Parameters:** `fit` (an *ArimaFit* or *EtsFit*), `h` (*Int*, the horizon), `level` (*Float64* or sequence, the levels of the intervals in percent), `xreg` (*Matrix*, h × k future values of the regressors of an ARIMA model).

**Returns:** a named tuple with `mean` (h), `lower` and `upper` (h × len(level)), `level`, and `se` (ARIMA) or `var` (ETS; `NaN` for a multiplicative trend).

## Exponential Smoothing: `ets`

```julia
ets(y; m = 1, model = nothing, damped = nothing, additive_only = false,
    allow_multiplicative_trend = false, restrict = true, ic = "aicc",
    bounds = "both", lower = [1e-4, 1e-4, 1e-4, 0.8],
    upper = [0.9999, 0.9999, 0.9999, 0.98], nmse = 3) -> EtsFit
```

Finds the best exponential smoothing state space model, as `ets()` of the R package forecast.

**Parameters:**
`y` : *AbstractVector*<br>
the time series; missing values as `NaN`.

`m` : *Int*, default = *1*<br>
the seasonal period; seasonal models need 2 ≤ m ≤ 24 and n > m.

`model` : *String* or *nothing*, default = *nothing* (*"ZZZ"*, but simple exponential smoothing for a constant series)<br>
three letters of the error (A, M, Z), the trend (N, A, M, Z) and the season (N, A, M, Z); Z lets the function choose.

`damped` : *Bool* or *nothing*, default = *nothing*<br>
damped trends only (*true*), none (*false*) or both (*nothing*).

`additive_only`, `allow_multiplicative_trend`, `restrict` : *Bool*, defaults = *false, false, true*<br>
restrict the space to additive models, add multiplicative trends, exclude the models with infinite variance.

`ic` : *String*, default = *"aicc"*<br>
selection criterion: *"aicc"*, *"aic"* or *"bic"*.

`bounds` : *String*, default = *"both"*<br>
parameter space: *"usual"* (the `lower`/`upper` bounds), *"admissible"* or *"both"*.

`lower`, `upper` : *Vector* of 4 *Float64*<br>
bounds of α, β, γ and φ.

`nmse` : *Int*, default = *3*<br>
horizon (1–30) of the average multistep mean squared error `amse`.

**Returns:**
*EtsFit* with the keys `method` (e.g. *"ETS(M,Ad,M)"*), `components` (error, trend, season, damped), `error` (1 A, 2 M), `trend` and `season` (0 N, 1 A, 2 M), `damped`, `m`, `par` (parameters and initial states, R's `$par`), `alpha`, `beta`, `gamma`, `phi` (`nothing` if absent), `initstate`, `states` ((n + 1) × states), `lik`, `loglik`, `aic`, `aicc`, `bic`, `mse`, `amse`, `sigma2`, `residuals`, `fitted`, `nobs`, `k`, `models` (all estimated models as `Dict`s), `ic` and `x`.

## Differencing Tests

```julia
ndiffs(x; alpha = 0.05, max_d = 2) -> Int
nsdiffs(x, m; max_D = 1) -> Int
seasonal_strength(y, m) -> Float64
na_interp(x, m = 1) -> Vector{Float64}
is_constant(x) -> Bool
kpss_stat(x) -> Float64
```

`ndiffs` and `nsdiffs` are forecast's functions with `test = "kpss"` and `test = "seas"`; `seasonal_strength` is `seas.heuristic()`, which first fills missing values with `na_interp`, forecast's `na.interp()` (linear interpolation, or a robust STL decomposition for seasonal series); `is_constant` is forecast's `is.constant()` (a mean relative difference of at most 1.5·10⁻⁸). As in R, `seasonal_strength` throws an `ArgumentError` for at most two seasonal periods, `na_interp` for fewer than two observed values, and a strength of 0/0 is NaN; `nsdiffs` then warns and uses no seasonal difference.

## Panels: `panelauto`

```julia
panelauto(data, vars, dimensions; estimate = auto_arima, frequency = 1,
          preestimation = nothing, postestimation = nothing, gaps = "warn",
          time_step = nothing, on_error = "stop", reverse = false,
          progress = false, keep_models = true, save = nothing,
          kwargs...) -> PanelAutoResult
```

**Parameters:**
`data` : *DataFrame*<br>
the data in long format.

`vars` : *String* or *Vector{String}*<br>
the numeric variables to model.

`dimensions` : *String* or *Vector{String}*<br>
the grouping dimensions followed by the time dimension; their combinations must be unique and not missing. Numeric values and `Dates` time types are supported; dates at a `frequency` of 1, 4 or 12 are counted in calendar years, quarters or months (as R does), so that monthly dates are equally spaced and forecast times are the next periods (e.g. 2005-01-01, 2005-02-01).

`estimate` : *Function*, default = *auto_arima*<br>
a function of the series (a `Vector{Float64}`, `NaN` for missing values). If it has a keyword argument `m`, `frequency` is passed to it.

`frequency` : *Int*, default = *1*<br>
the seasonal period of the series.

`preestimation` : *Function* or *nothing*<br>
a function of the data of a group returning the transformed data (same rows and dimension values).

`postestimation` : *Function* or *nothing*<br>
a function `(data, model)` or `(data, model; variable)` returning `(data = ..., model = ...)` or a `Dict` with `"data"` and `"model"`; new variables are collected in the result.

`gaps` : *String*, default = *"warn"*<br>
unequally spaced time values: *"warn"* (treated as equally spaced), *"stop"* or *"fill"* (`NaN` in the missing periods; values between periods raise an error).

`time_step` : *Real* or *nothing*<br>
the length of a period in the units of the time dimension (milliseconds for `DateTime`, days for `Date`); by default the smallest difference.

`on_error` : *String*, default = *"stop"*<br>
a failing estimation: *"stop"*, *"warn"* (kept with its message) or *"skip"*.

`reverse` : *Bool*, default = *false*<br>
estimate every series in reverse time order, so that forecasts are backcasts.

`progress` : *Bool*, default = *false*<br>
report the number of estimated groups.

`keep_models` : *Bool*, default = *true*<br>
keep the fitted models; *false* keeps their summary only (no forecasts).

`save` : *String* or *nothing*<br>
serialize the result to this file (`Serialization`).

`kwargs...`<br>
further arguments of `estimate`.

**Returns:**
*PanelAutoResult* with the fields `data` (the data with the variables added by pre- and post-estimation), `models` (a vector of `label => record` pairs, labels *"variable=…;dimension=…"*; records with the keys `variable`, `group`, `model`, `error`, `last_time`, `step`) and `info` (`dimensions`, `group_dimensions`, `time_dimension`, `frequency`, `reverse`, `groups`, `summary`).

## Results of `panelauto`

```julia
as_data_frame(x) -> DataFrame
summarize(x) -> NamedTuple
panelauto_heterogeneity(x) -> DataFrame
panelauto_forecast(x, h = 1; level = 95) -> DataFrame
```

`as_data_frame` gives one row per series: `label`, `variable`, the grouping dimensions (renamed `group_<name>` if they clash with an output column), `class`, `p`, `d`, `q`, `P`, `D`, `Q`, `period`, `constant`, `loglik`, `aic`, `aicc`, `bic`, `nobs`, `ncoef` (number of coefficients without σ²), for ETS fits `error_type`, `trend`, `damped`, `season`, `m`, `alpha`, `beta`, `gamma`, `phi`, `sigma2`, and `error` (the message of a failed estimation). `summarize` returns `models` and `heterogeneity`. `panelauto_heterogeneity` gives, for every variable and order or ETS component, `series`, `distinct`, `mode`, `modal_share`, `mean` and `sd`. `panelauto_forecast` gives `variable`, the grouping dimensions, `step`, `time` (`missing` with `reverse = true`), `mean`, `lower` and `upper`.

## R's `optim()`: `optim`

```julia
optim(par, fn; method = "BFGS", hessian = false, maxit = nothing,
      parscale = nothing, ndeps = nothing, reltol = √eps(), abstol = -Inf)
```

The BFGS (`vmmin`) and Nelder–Mead (`nmmin`) minimizers of R with numerical gradients and `optimhess()`; returns a named tuple `(par, value, convergence, fncount, grcount, hessian)`.
