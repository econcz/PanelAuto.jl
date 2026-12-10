# PanelAuto.jl — Automatic ARIMA and Exponential Smoothing in Time Series and Panels

**PanelAuto.jl** brings the automatic time-series estimators of the R package [forecast](https://cran.r-project.org/package=forecast) to Julia and applies them to every series of a multidimensional panel. `auto_arima` is the Hyndman–Khandakar (2008) algorithm of `auto.arima()`, and `ets` selects the best exponential smoothing state space model ETS(E,T,S) of Hyndman et al. (2002, 2008), as `ets()` does. Both are ported line by line from R, together with the routines they rest on: R's `stats::arima()` (the Kalman-filter likelihood of Gardner, Harvey and Phillips, 1980, and the conditional sum of squares), the BFGS and Nelder–Mead minimizers of R's `optim()`, the KPSS test and the STL decomposition. The selected models, criteria and forecasts are therefore those of R (see [Correspondence with R, Python and Stata](#correspondence-with-r-python-and-stata)). `panelauto` estimates every series of a panel (a `DataFrame` in long format) and collects one table of the selected models, the dispersion of their orders or components across the panels, and forecasts or backcasts of all series. All calculations use `Float64` precision.

Version 1.0.0 is the Julia implementation of [pypanelauto](https://github.com/econcz/pypanelauto) 1.0.0 and corresponds to the R package [rpanelauto](https://github.com/econcz/rpanelauto) 1.2.0 with forecast 9.0 and to the Stata commands `arimaauto` (option `r`), `etsauto`, [`xtarimau`](https://github.com/econcz/stata-xtarimau) and [`xtetsu`](https://github.com/econcz/stata-xtetsu). To reverse time series and estimate models on the reversed data, see [PanelRev.jl](https://github.com/econcz/PanelRev.jl) (R: [rpanelrev](https://github.com/econcz/rpanelrev), Python: [pypanelrev](https://github.com/econcz/pypanelrev), Stata: [`xtrevu`](https://github.com/econcz/stata-xtrevu)). Changes between versions are listed in [CHANGELOG.md](https://github.com/econcz/PanelAuto.jl/blob/main/CHANGELOG.md).

## Contents

- [Installation](#installation)
- [How PanelAuto Works](#how-panelauto-works): [In Plain Terms](#in-plain-terms), [Notation](#notation), [Choosing the Differences](#choosing-the-differences), [Fitting One Model](#fitting-one-model), [Information Criteria](#information-criteria-and-rejected-models), [The Stepwise Search](#the-stepwise-search), [Exponential Smoothing](#exponential-smoothing), [Forecasts](#forecasts), [Panels](#panels-panelauto)
- [Examples](#examples):
  [1. Quick Example](#1-quick-example-auto_arima),
  [2. Forecasts](#2-forecasts-forecast_arima),
  [3. Exponential Smoothing](#3-exponential-smoothing-ets-and-forecast_ets),
  [4. Bulk Search](#4-bulk-search-stepwise--false),
  [5. Fixed Orders](#5-fixed-orders-arima),
  [6. Differencing Tests](#6-differencing-tests),
  [7. Tracing the Search](#7-tracing-the-search-trace--true),
  [8. A Panel of ARIMA Models](#8-a-panel-of-arima-models-panelauto),
  [9. A Panel of ETS Models](#9-a-panel-of-ets-models),
  [10. Backcasting](#10-backcasting-reverse--true),
  [11. Failing Series](#11-failing-series-on_error),
  [12. Pre- and Post-Estimation](#12-pre--and-post-estimation),
  [13. Regression with ARIMA Errors](#13-regression-with-arima-errors-xreg),
  [14. Gaps](#14-gaps-in-the-time-dimension-gaps),
  [15. Summaries Only](#15-summaries-only-keep_models--false),
  [16. Fitted Values and All ETS Models](#16-fitted-values-residuals-and-all-ets-models),
  [17. The Examples of Stata's xtarimau and xtetsu](#17-the-examples-of-statas-xtarimau-and-xtetsu)
- [User Reference](#user-reference)
- [Warnings and Troubleshooting](#warnings-and-troubleshooting)
- [Correspondence with R, Python and Stata](#correspondence-with-r-python-and-stata)
- [Limitations](#limitations)
- [What's New in 1.0.0](#whats-new-in-100)
- [Citing](#citing)
- [Acknowledgments](#acknowledgments) · [Bibliography](#bibliography) · [License](#license)

## Installation

```julia
using Pkg
Pkg.add(url = "https://github.com/econcz/PanelAuto.jl")
```

The package requires Julia ≥ 1.10 and depends on DataFrames.jl and SpecialFunctions.jl (and the standard libraries LinearAlgebra, Statistics, Dates, Logging and Serialization).

## How PanelAuto Works

### In Plain Terms

A seasonal ARIMA model describes a time series by how many times it has to be differenced to become stationary (d regular and D seasonal differences), how the differenced series depends on its own past values (the autoregressive orders p and P) and on past shocks (the moving-average orders q and Q), and whether it has a mean or a drift. An exponential smoothing (ETS) model describes it instead by a level, a trend and a season that are updated by every new observation, with additive or multiplicative errors. Both families contain many candidate models, and choosing among them by hand is slow and subjective.

The automatic procedures of the R package forecast choose a model by rules that have been tested on thousands of series: `auto.arima()` first decides the differencing by statistical tests and then searches the orders by an information criterion, `ets()` fits every admissible exponential smoothing model and keeps the best one. PanelAuto.jl ports both, and `panelauto` applies either (or any other estimator) to every series of a panel: every country, firm or product gets its own model, and the results are gathered in one table.

### Notation

| Symbol | Meaning | In the package |
|---|---|---|
| y_t, n | the series and its number of non-missing observations | `y`, `fit[:nobs]` (after differencing) |
| m | seasonal period (12 monthly, 4 quarterly, 1 non-seasonal) | `m`, `fit[:arma][5]` |
| p, d, q | non-seasonal AR order, differences, MA order | `fit[:arma][1]`, `fit[:arma][6]`, `fit[:arma][2]` |
| P, D, Q | seasonal AR order, differences, MA order | `fit[:arma][3]`, `fit[:arma][7]`, `fit[:arma][4]` |
| φ(B), θ(B), Φ(Bᵐ), Θ(Bᵐ) | AR and MA polynomials of the backshift operator B | `fit[:coef]` (`ar1…`, `ma1…`, `sar1…`, `sma1…`) |
| c, δ | mean (d + D = 0) or drift (d + D = 1) | coefficient `intercept` or `drift` |
| σ² | innovation variance | `fit[:sigma2]` |
| L | log-likelihood | `fit[:loglik]` |
| k | number of estimated parameters plus one (σ²) | `npar` in the formulas below |
| α, β, γ, φ | ETS smoothing parameters of level, trend, season and damping | `fit[:alpha]`, `fit[:beta]`, `fit[:gamma]`, `fit[:phi]` |
| ℓ_t, b_t, s_t | ETS level, trend and seasonal states | `fit[:states]` |

The model is φ(B) Φ(Bᵐ) (1 − B)ᵈ (1 − Bᵐ)ᴰ (y_t − c − δt − x_tᵀβ) = θ(B) Θ(Bᵐ) ε_t with ε_t ~ N(0, σ²).

### Choosing the Differences

**Seasonal differences (D).** `nsdiffs(test = "seas")`: if n > 2m, the series is decomposed by STL (`mstl()` = `stl(s.window = 11)`, two inner loess iterations, Cleveland et al., 1990) into trend, season S and remainder R, and one seasonal difference is taken if the seasonal strength max(0, min(1, 1 − var(R) / var(R + S))) exceeds 0.64. The STL smoother is a port of R's `stl.f` (`stless`, `stlest`, `stlss`, `stlma`). With regressors, the test is run on the residuals of the regression of y on them.

**Regular differences (d).** `ndiffs(test = "kpss")`: the KPSS statistic of the level-stationarity test with the lag truncation trunc(3√n / 13) (`urca::ur.kpss(type = "mu")`) is compared with the critical values 0.347, 0.463, 0.574 and 0.739; its p-value is interpolated in (0.10, 0.05, 0.025, 0.01). While p < 0.05 and d < 2, the series is differenced once more. The test runs on the seasonally differenced series. A constant series needs no difference.

### Fitting One Model

Every model is fitted as R's `stats::arima()` does, by **CSS-ML**:

1. **Conditional sum of squares.** The parameters minimizing ½ log(Σ e_t² / n_used) over t > n_cond (n_cond = p + mP + d + mD) are found by R's BFGS minimizer `vmmin` (at most 100 iterations, relative tolerance √ε, numerical gradients with steps 10⁻³, parameters scaled by `parscale`, i.e. 1 for ARMA terms and 10 standard errors of the initial regression for the regression terms).
2. **Exact maximum likelihood.** Starting from the CSS estimates (rejected if their AR part is non-stationary), the Gaussian likelihood is computed by the Kalman filter of Gardner, Harvey and Phillips (1980) (`ARIMA_Like`; initial state covariance of the stationary part by `getQ0`, diffuse prior κ = 10⁶ for the differenced states) and maximized by BFGS over the transformed AR parameters (Jones, 1980: tanh and the Durbin–Levinson recursion, so that the AR part stays stationary). MA polynomials with roots inside the unit circle are inverted (`maInvert`).
3. **Coefficient covariance.** The numerical Hessian of `optimhess()` gives var(β̂) = A (H · n_used)⁻¹ Aᵀ with the Jacobian A of the AR transformation; a singular Hessian (reciprocal condition number below ε) makes the fit fail, as `solve()` does in R.

A mean (d + D = 0) is an intercept, a drift (d + D = 1) a regression on t = 1, …, n; with other regressors, the model is a regression with ARIMA errors whose regressors are differenced together with y.

### Information Criteria and Rejected Models

With k = number of estimated coefficients + 1 and n* = n − d − mD:

| Criterion | Formula |
|---|---|
| AIC | −2L + 2k |
| AICc | AIC + 2k(k + 1) / (n* − k − 1) |
| BIC | AIC + k (log n* − 2) |

With `approximation = true` (default for n > 150 or m > 12), the search uses the CSS fits with AIC = offset + n* log σ²_CSS + 2k, where the offset −2L − n log σ² comes from the ML fit of the model without ARMA terms. A model is **rejected** (criterion = Inf) if its fit fails, if its AR or MA polynomial has a root of modulus below 1.01, or if a coefficient variance is not positive (`checkarima()`). After a fit is accepted, σ² is replaced by the unbiased Σe² / (n* − k + 1), which is used by the forecasts.

### The Stepwise Search

| Step | Models |
|---|---|
| start | ARIMA(2,d,2)(1,D,1), (0,d,0)(0,D,0), (1,d,0)(1,D,0), (0,d,1)(0,D,1) with the constant of d + D, and (0,d,0)(0,D,0) without it (for n < 10: at most order 1, no seasonal terms) |
| neighbors, in this order | P − 1, Q − 1, P + 1, Q + 1, (P − 1, Q − 1), (P − 1, Q + 1), (P + 1, Q − 1), (P + 1, Q + 1), p − 1, q − 1, p + 1, q + 1, (p − 1, q − 1), (p − 1, q + 1), (p + 1, q − 1), (p + 1, q + 1) |
| move | to the first neighbor that improves the criterion; then start again from it |
| constant | if no neighbor improves, the model with the constant switched (if allowed) |
| stop | when no model improves or 94 models (`nmodels`) have been fitted |
| limits | p, q ≤ 5 and ≤ n/3; P, Q ≤ 2 and ≤ n/(3m); p, q < m in seasonal models |

Models fitted before are not fitted again. With `stepwise = false`, all models with p + q + P + Q ≤ 5 (`max_order`) are fitted, with and without the constant. With the approximation, the models are refitted by ML in the order of their approximate criteria until one is accepted.

### Exponential Smoothing

| Component | Additive | Multiplicative |
|---|---|---|
| error | y_t = μ_t + ε_t | y_t = μ_t (1 + ε_t) |
| trend N, A, Ad, M, Md | ℓ_{t−1}, ℓ_{t−1} + b_{t−1}, ℓ_{t−1} + φb_{t−1} | ℓ_{t−1} b_{t−1}, ℓ_{t−1} b_{t−1}^φ |
| season | μ_t + s_{t−m} | μ_t · s_{t−m} |

The states are updated by α, β, γ and damped by φ (Hyndman et al., 2008, Table 2.1; `etscalc()`). The **model space** has the errors A and M, the trends N, A, Ad (and M, Md with `allow_multiplicative_trend = true`), the seasons N, A, M, except the models with infinite forecast variance (A error with M trend or season; M error with M trend and A season) unless `restrict = false`; multiplicative components require positive data, seasonal models 2 ≤ m ≤ 24 and n > m. **Initial states** come from `initstate()`: a classical decomposition by centered moving averages (for fewer than three seasons, a regression on a trend and one pair of Fourier terms) and a regression on the first max(10, 2m) seasonally adjusted values. The **likelihood** n log Σε_t² (+ 2 Σ log|μ_t| for multiplicative errors) is minimized over the parameters and the initial states by R's Nelder–Mead `nmmin` (at most 2,000 evaluations) inside the usual bounds (`lower`, `upper`, β < α, γ < 1 − α) and/or the admissible region of the state space model (`bounds`). AIC = L* + 2k, AICc and BIC as above with k = number of parameters and initial states plus one; σ² = Σε² / (n − k + 1).

### Forecasts

**ARIMA** (`forecast_arima`): the Kalman filter is run forward from the last state (`KalmanForecast()`); the forecast variance is the filter's variance times σ², and the intervals are ŷ ± z_{(1+level)/2} · se. Regression terms (mean, drift, `xreg`) are added; future values of `xreg` must be supplied. **ETS** (`forecast_ets`): point forecasts from the last state and analytical variances of the model classes 1–3 of Hyndman et al. (2008) (`class1()`, `class2()`, `class3()`); models with a multiplicative trend have point forecasts only.

### Panels: `panelauto`

`panelauto(data, vars, dimensions; estimate)` takes a `DataFrame` in long format; the last of `dimensions` is the time dimension, the others define the panels. For every group and variable:

1. the observations are ordered by time and their spacing is checked: the step is `time_step` or the smallest difference; unequally spaced values warn and are treated as equally spaced (`gaps = "warn"`), stop (`"stop"`) or are filled with `NaN` in the missing periods (`"fill"`);
2. with `reverse = true`, the series is reversed (its forecasts are backcasts);
3. `preestimation(data)` transforms the data of the group;
4. `estimate(series; kwargs...)` is called (by default `auto_arima`; if `estimate` has a keyword argument `m`, the `frequency` is passed to it); a failure stops (`on_error = "stop"`), is kept with its message (`"warn"`) or is skipped (`"skip"`);
5. `postestimation(data, model[; variable])` may add variables (e.g. fitted values), which are collected in the result.

`as_data_frame`, `panelauto_heterogeneity` and `panelauto_forecast` read the result.

## Examples

The examples use AirPassengers (`air`, monthly, 1949–1960) and the Grunfeld investment data (`grunfeld.csv`: ten firms, `company`, `year` 1935–1954, `invest`, `mvalue`, `kstock`; `grunfeld3.csv`: the first three firms and `invest`), shipped as CSV files in `test/data`.

### 1. Quick Example: `auto_arima`

```julia
using PanelAuto, DataFrames, DelimitedFiles

air = vec(readdlm("test/data/air.csv", ',', Float64; skipstart = 1))
fit = auto_arima(air; m = 12)
arima_string(fit)
Dict(zip(fit[:coef_names], round.(fit[:coef]; digits = 4)))
(fit[:loglik], fit[:aic], fit[:aicc], fit[:bic], fit[:sigma2])
```

```text
"ARIMA(2,1,1)(0,1,0)[12]"
Dict("ar1" => 0.596, "ma1" => -0.9819, "ar2" => 0.2143)
(-504.9239, 1017.8477, 1018.1652, 1029.3485, 132.3447)
```

The same as `forecast::auto.arima(AirPassengers)` in R, `pa.auto_arima(air, m=12)` in Python and `arimaauto air, r period(12)` in Stata.

### 2. Forecasts: `forecast_arima`

```julia
fc = forecast_arima(fit, 3; level = [80, 95])
fc.mean, fc.lower, fc.upper
```

```text
[445.6349, 420.395, 449.1983]
[430.89 423.085; 403.091 393.93; 429.773 419.489]
[460.38 468.185; 437.699 446.86; 468.624 478.907]
```

### 3. Exponential Smoothing: `ets` and `forecast_ets`

```julia
e = ets(air; m = 12)
e[:method], e[:loglik], e[:aicc]
f = forecast_ets(e, 3)
f.mean, f.upper[:, 2]
```

```text
("ETS(M,Ad,M)", -679.5832, 1400.6384)
([441.8018, 434.1186, 496.63], [475.7174, 475.3379, 551.6887])
```

`e[:models]` lists all estimated models; `model = "MAM"`, `damped = false`, `additive_only = true` or `ic = "bic"` restrict the model space or change the criterion.

### 4. Bulk Search: `stepwise = false`

```julia
b = auto_arima(air; m = 12, stepwise = false, ic = "aic")
arima_string(b), b[:loglik]
```

```text
("ARIMA(2,1,1)(2,1,0)[12]", -502.8292)
```

### 5. Fixed Orders: `arima`

```julia
f5 = arima(air; order = (0, 1, 1), seasonal = (0, 1, 1), period = 12)
f5[:coef], f5[:loglik]                     # [-0.3087, -0.1074], -507.5014
```

`arima` is R's `stats::arima()`: `method = "CSS-ML"` (default), `"ML"` or `"CSS"`, `xreg`, `include_mean`, `fixed` and `init`.

### 6. Differencing Tests

```julia
ndiffs(air), nsdiffs(air, 12), seasonal_strength(air, 12)
```

```text
(1, 1, 0.940672)
```

### 7. Tracing the Search: `trace = true`

```julia
auto_arima(log.(air); m = 12, trace = true)
```

```text
 ARIMA(2,1,2)(1,1,1)[12]                    : Inf
 ARIMA(0,1,0)(0,1,0)[12]                    : -434.799
 ARIMA(1,1,0)(1,1,0)[12]                    : -474.6299
 ARIMA(0,1,1)(0,1,1)[12]                    : -483.2101
 ...
 Best model: ARIMA(0,1,1)(0,1,1)[12]
```

### 8. A Panel of ARIMA Models: `panelauto`

```julia
M, _ = readdlm("test/data/grunfeld3.csv", ','; header = true)
d = DataFrame(company = Int.(M[:, 1]), year = Int.(M[:, 2]),
              invest = Float64.(M[:, 3]))
p = panelauto(d, "invest", ["company", "year"])
as_data_frame(p)
panelauto_heterogeneity(p)
panelauto_forecast(p, 2)
```

```text
3×19 DataFrame
 Row │ label                      variable  company  class     p      d      q   …  loglik     aic      aicc     bic      nobs   ncoef  error
─────┼──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
   1 │ variable=invest;company=1  invest          1  ArimaFit      0      1      0  -117.682   239.365  240.115  241.254     19      1  missing
   2 │ variable=invest;company=2  invest          2  ArimaFit      0      1      0  -116.14    234.281  234.516  235.225     19      0  missing
   3 │ variable=invest;company=3  invest          3  ArimaFit      0      1      0   -91.4698  184.94   185.175  185.884     19      0  missing

6×7 DataFrame
 Row │ variable  company  step   time     mean     lower     upper
─────┼────────────────────────────────────────────────────────────────
   1 │ invest          1      1   1955.0  1548.23  1309.62   1786.84
   2 │ invest          1      2   1956.0  1609.76  1272.32   1947.21
   3 │ invest          2      1   1955.0   459.3    245.159   673.441
   4 │ invest          2      2   1956.0   459.3    156.459   762.141
   5 │ invest          3      1   1955.0   189.6    131.149   248.051
   6 │ invest          3      2   1956.0   189.6    106.938   272.262
```

The same table as `summary(panelauto(...))` in R and `r(models)` and `r(forecasts)` of `xtarimau invest if company <= 3, r forecast(2)` in Stata.

### 9. A Panel of ETS Models

```julia
e = panelauto(d, "invest", ["company", "year"]; estimate = ets)
select(as_data_frame(e), :company, :error_type, :trend, :damped, :season,
       :alpha, :loglik, :aicc)
panelauto_heterogeneity(e)
```

```text
 Row │ company  error_type  trend   damped  season  alpha     loglik    aicc
─────┼──────────────────────────────────────────────────────────────────────────
   1 │       1  M           N        false  N       0.9999    -123.566  254.632
   2 │       2  A           N        false  N       0.413141  -123.335  254.17
   3 │       3  A           N        false  N       0.9999     -97.35   202.2
```

The heterogeneity codes the components as Stata's `xtetsu`: `error_type` 1 A, 2 M; `trend` and `season` 0 N, 1 A, 2 M; `damped` 0 or 1.

### 10. Backcasting: `reverse = true`

```julia
panelauto_forecast(panelauto(d, "invest", ["company", "year"];
                             reverse = true), 2)
```

```text
 Row │ variable  company  step   time     mean     lower       upper
─────┼────────────────────────────────────────────────────────────────────
   1 │ invest          1      1  missing  256.068    17.4572   494.68
   2 │ invest          1      2  missing  194.537  -142.91     531.984
   ...
```

### 11. Failing Series: `on_error`

```julia
broken = copy(d)
broken.invest[broken.company .== 2] .= NaN
res = panelauto(broken, "invest", ["company", "year"]; on_error = "warn")
select(as_data_frame(res), :company, :p, :d, :q, :error)
```

A failing series stops (`"stop"`, the default), is kept with its error message (`"warn"`) or is left out (`"skip"`).

### 12. Pre- and Post-Estimation

```julia
function post(data, model; variable)
    data = copy(data)
    data[!, variable * "_fit"] = model[:fitted]
    (data = data, model = model)
end
fit = panelauto(d, "invest", ["company", "year"]; postestimation = post)
first(fit.data, 3)
```

### 13. Regression with ARIMA Errors: `xreg`

```julia
usacc = vec(readdlm("test/data/usacc.csv", ',', Float64; skipstart = 1))
trend = reshape(collect(1.0:length(usacc)), :, 1)
f = auto_arima(usacc; m = 12, xreg = trend, xreg_names = ["trend"])
arima_string(f), f[:coef], f[:aicc]
forecast_arima(f, 2; xreg = [73.0; 74.0;;]).mean
```

```text
("Regression with ARIMA(1,0,0)(1,0,0)[12] errors",
 [0.732, 0.8509, 9717.7502, -14.216], 1076.5119)
[8259.006, 7335.034]
```

The same as R's `auto.arima(USAccDeaths, xreg = cbind(trend = 1:72))` (intercept 9717.776, trend −14.2161, AICc 1076.512, forecasts 8259.006 and 7335.035). The likelihood is flat along the intercept–trend ridge, so coefficients of such models may differ from R in the fourth significant digit.

### 14. Gaps in the Time Dimension: `gaps`

```julia
M, _ = readdlm("test/data/grunfeld3.csv", ','; header = true)
d = DataFrame(company = Int.(M[:, 1]), year = Int.(M[:, 2]),
              invest = Float64.(M[:, 3]))
g = d[.!((d.company .== 1) .& in.(d.year, Ref([1940, 1941]))), :]
fill_ = panelauto(g, "invest", ["company", "year"]; gaps = "fill")
select(as_data_frame(fill_), :company, :p, :d, :q, :nobs, :aicc)
panelauto(g, "invest", ["company", "year"]; gaps = "stop")
```

```text
 Row │ company  p      d      q      nobs   aicc
─────┼──────────────────────────────────────────────
   1 │       1      0      2      1     16  205.43
   2 │       2      0      1      0     19  234.516
   3 │       3      0      1      0     19  185.175
PanelAutoError: Unequally spaced values of 'year' in group company=1. Use gaps = "warn" or "fill".
```

With the default `gaps = "warn"`, a warning is logged and the series is treated as equally spaced. The `"fill"` table is the same as in R.

### 15. Summaries Only: `keep_models = false`

```julia
k = panelauto(d, "invest", ["company", "year"]; keep_models = false)
as_data_frame(k)                 # available
panelauto_forecast(k, 2)         # PanelAutoError: The models were dropped (keep_models = false).
```

### 16. Fitted Values, Residuals and All ETS Models

```julia
ukgas = vec(readdlm("test/data/ukgas.csv", ',', Float64; skipstart = 1))
m = ets(ukgas; m = 4)
m[:method], m[:aicc]                     # ("ETS(M,A,M)", 1256.5583)
m[:fitted][1:3], m[:residuals][1:3]      # [166.448, 132.839, 82.44], [-0.0381, -0.0236, 0.0286]
DataFrame(m[:models])                    # all estimated models
```

### 17. The Examples of Stata's `xtarimau` and `xtetsu`

The R-compatible examples of the Stata help files of [`xtarimau`](https://github.com/econcz/stata-xtarimau) (Examples 6 and 7) and [`xtetsu`](https://github.com/econcz/stata-xtetsu) (Examples 5 and 6) use all ten firms of the Grunfeld data (`test/data/grunfeld.csv`). The Stata command is shown in the comment above each call.

```julia
M, _ = readdlm("test/data/grunfeld.csv", ','; header = true)
d  = DataFrame(company = Int.(M[:, 1]), year = Int.(M[:, 2]),
               invest = Float64.(M[:, 3]), mvalue = Float64.(M[:, 4]))
d3 = d[d.company .<= 3, :]
arima_cols = [:company, :p, :d, :q, :constant, :aicc]

# xtarimau invest if company <= 3, r forecast(2) heterogeneity
r = panelauto(d3, "invest", ["company", "year"])
as_data_frame(r)[:, arima_cols]
panelauto_forecast(r, 2)
```

```text
 Row │ company  p  d  q  constant  aicc
─────┼─────────────────────────────────────
   1 │       1  0  1  0      true  240.115
   2 │       2  0  1  0     false  234.516
   3 │       3  0  1  0     false  185.175
 Row │ variable  company  step  time    mean     lower     upper
─────┼──────────────────────────────────────────────────────────────
   1 │ invest          1     1  1955.0  1548.23  1309.62   1786.84
   2 │ invest          1     2  1956.0  1609.76  1272.32   1947.21
   3 │ invest          2     1  1955.0   459.3    245.159   673.441
   4 │ invest          2     2  1956.0   459.3    156.459   762.141
   5 │ invest          3     1  1955.0   189.6    131.149   248.051
   6 │ invest          3     2  1956.0   189.6    106.938   272.262
```

```julia
# xtarimau invest if company <= 3, r reverse forecast(1)
b = panelauto(d3, "invest", ["company", "year"]; reverse = true)
panelauto_forecast(b, 1)             # backcasts of 1934
```

```text
 Row │ variable  company  step  time     mean     lower      upper
─────┼────────────────────────────────────────────────────────────────
   1 │ invest          1     1  missing  256.068   17.4572   494.68
   2 │ invest          2     1  missing  209.9     -4.24127  424.041
   3 │ invest          3     1  missing   33.1    -25.3509    91.5509
```

```julia
# xtarimau invest, r heterogeneity
panelauto_heterogeneity(panelauto(d, "invest", ["company", "year"]))
```

```text
 Row │ variable  order  series  distinct  mode  modal_share  mean  sd
─────┼──────────────────────────────────────────────────────────────────────
   1 │ invest    p          10         1   0.0          1.0   0.0  0.0
   2 │ invest    d          10         2   1.0          0.9   1.1  0.316228
   3 │ invest    q          10         2   0.0          0.9   0.1  0.316228
   4 │ invest    P          10         1   0.0          1.0   0.0  0.0
   5 │ invest    D          10         1   0.0          1.0   0.0  0.0
   6 │ invest    Q          10         1   0.0          1.0   0.0  0.0
```

```julia
# xtarimau mvalue, r ic(bic)
m = panelauto(d, "mvalue", ["company", "year"]; ic = "bic")
as_data_frame(m)[:, [:company, :p, :d, :q, :constant, :bic]]

# xtarimau invest, r nostepwise approximation(false)
x = panelauto(d, "invest", ["company", "year"]; stepwise = false,
              approximation = false)
as_data_frame(x)[:, arima_cols]
```

```text
 Row │ company  p  d  q  constant  bic
─────┼─────────────────────────────────────
   1 │       1  0  0  0      true  334.01
   2 │       2  0  0  0      true  290.019
   3 │       3  0  0  1      true  300.181
   4 │       4  0  0  0      true  264.88
   5 │       5  0  1  0     false  188.793
   6 │       6  0  2  1     false  202.245
   7 │       7  0  0  1      true  192.002
   8 │       8  0  1  0     false  246.049
   9 │       9  1  0  0      true  229.207
  10 │      10  0  0  1      true  149.992
 Row │ company  p  d  q  constant  aicc
─────┼──────────────────────────────────────
   1 │       1  0  1  0      true  240.115
   2 │       2  3  1  0     false  233.527
   3 │       3  0  1  0     false  185.175
   4 │       4  0  1  0     false  174.122
   5 │       5  0  1  1     false  154.462
   6 │       6  0  2  1     false  135.656
   7 │       7  0  1  0     false  150.759
   8 │       8  3  1  0      true  149.742
   9 │       9  0  1  0     false  144.869
  10 │      10  2  1  0     false   53.4764
```

```julia
ets_cols = [:company, :error_type, :trend, :damped, :season]

# xtetsu invest, heterogeneity
panelauto_heterogeneity(panelauto(d, "invest", ["company", "year"]; estimate = ets))

# xtetsu invest if company <= 3, forecast(2) heterogeneity
e = panelauto(d3, "invest", ["company", "year"]; estimate = ets)
as_data_frame(e)[:, vcat(ets_cols, :aicc)]
panelauto_forecast(e, 2)

# xtetsu invest if company <= 3, reverse forecast(1)
panelauto_forecast(panelauto(d3, "invest", ["company", "year"];
                             estimate = ets, reverse = true), 1)

# xtetsu mvalue, ic(bic) model(ZZN)
em = panelauto(d, "mvalue", ["company", "year"]; estimate = ets, ic = "bic",
               model = "ZZN")
as_data_frame(em)[:, vcat(ets_cols, :bic)]
```

```text
 Row │ variable  order       series  distinct  mode  modal_share  mean  sd
─────┼───────────────────────────────────────────────────────────────────────────
   1 │ invest    error_type      10         2   2.0          0.6   1.6  0.516398
   2 │ invest    trend           10         2   0.0          0.7   0.3  0.483046
   3 │ invest    damped          10         1   0.0          1.0   0.0  0.0
   4 │ invest    season          10         1   0.0          1.0   0.0  0.0
 Row │ company  error_type  trend  damped  season  aicc
─────┼─────────────────────────────────────────────────────
   1 │       1  M           N       false  N       254.632
   2 │       2  A           N       false  N       254.17
   3 │       3  A           N       false  N       202.2
 Row │ variable  company  step  time    mean      lower    upper
─────┼──────────────────────────────────────────────────────────────
   1 │ invest          1     1  1955.0  1486.68   836.904  2136.46
   2 │ invest          1     2  1956.0  1486.68   556.451  2416.91
   3 │ invest          2     1  1955.0   535.824  315.636   756.013
   4 │ invest          2     2  1956.0   535.824  297.584   774.064
   5 │ invest          3     1  1955.0   189.599  129.545   249.653
   6 │ invest          3     2  1956.0   189.599  104.674   274.524
 Row │ variable  company  step  time     mean      lower     upper
─────┼────────────────────────────────────────────────────────────────
   1 │ invest          1     1  missing  322.42    187.105   457.735
   2 │ invest          2     1  missing  209.915   -10.0963  429.925
   3 │ invest          3     1  missing   33.1012  -26.9527   93.1551
 Row │ company  error_type  trend  damped  season  bic
─────┼─────────────────────────────────────────────────────
   1 │       1  A           N       false  N       340.165
   2 │       2  A           N       false  N       296.174
   3 │       3  A           N       false  N       307.391
   4 │       4  M           N       false  N       271.034
   5 │       5  M           N       false  N       205.575
   6 │       6  M           A       false  N       225.708
   7 │       7  M           N       false  N       196.303
   8 │       8  A           N       false  N       267.019
   9 │       9  A           N       false  N       233.829
  10 │      10  A           N       false  N       156.962
```

Keyword arguments that `panelauto` does not use (here `ic`, `stepwise`, `approximation` and `model`) are passed to the estimator, as Stata passes the options of `arimaauto` and `etsauto`. Stata's `if` and `in` correspond to subsetting the data frame. The default mode of Stata's `arimaauto` (without `r`), with its HEGY, DF-GLS and KPSS tests, has no counterpart in Julia.

## User Reference

The docstrings of the functions (`?auto_arima` in the REPL) describe their arguments and results; this section summarizes them. Results are `ArimaFit` and `EtsFit` objects, which wrap a `Dict{Symbol, Any}` (`fit[:coef]`, also `fit.coef`).

### Automatic ARIMA: `auto_arima`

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
use only the last `truncate` observations for the offset of the approximation.

`xreg` : *Matrix* or *nothing*, default = *nothing*<br>
regressors (n × k) of a regression with ARIMA errors; constant columns are ignored for the choice of the differences, and a rank-deficient matrix raises an error.

`xreg_names` : *Vector{String}* or *nothing*, default = *nothing*<br>
names of the regressors (default *"xreg"*, *"xreg1"*, …).

`allowdrift`, `allowmean` : *Bool*, default = *true*<br>
allow a drift (d + D = 1) or a mean (d + D = 0).

**Returns:**
*ArimaFit*: the best model, see below. Throws `PanelAutoError` if no model can be fitted.

### Fixed Orders: `arima`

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

### Forecasts: `forecast_arima` and `forecast_ets`

```julia
forecast_arima(fit, h = 10; level = [80, 95], xreg = nothing) -> NamedTuple
forecast_ets(fit, h = 10; level = [80, 95]) -> NamedTuple
```

**Parameters:** `fit` (an *ArimaFit* or *EtsFit*), `h` (*Int*, the horizon), `level` (*Float64* or sequence, the levels of the intervals in percent), `xreg` (*Matrix*, h × k future values of the regressors of an ARIMA model).

**Returns:** a named tuple with `mean` (h), `lower` and `upper` (h × len(level)), `level`, and `se` (ARIMA) or `var` (ETS; `NaN` for a multiplicative trend).

### Exponential Smoothing: `ets`

```julia
ets(y; m = 1, model = "ZZZ", damped = nothing, additive_only = false,
    allow_multiplicative_trend = false, restrict = true, ic = "aicc",
    bounds = "both", lower = [1e-4, 1e-4, 1e-4, 0.8],
    upper = [0.9999, 0.9999, 0.9999, 0.98], nmse = 3) -> EtsFit
```

Finds the best exponential smoothing state space model, as `ets()` of the R package forecast.

**Parameters:**
`y` : *AbstractVector*<br>
the time series, without missing values.

`m` : *Int*, default = *1*<br>
the seasonal period; seasonal models need 2 ≤ m ≤ 24 and n > m.

`model` : *String*, default = *"ZZZ"*<br>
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

### Differencing Tests

```julia
ndiffs(x; alpha = 0.05, max_d = 2) -> Int
nsdiffs(x, m; max_D = 1) -> Int
seasonal_strength(y, m) -> Float64
na_interp(x, m = 1) -> Vector{Float64}
is_constant(x) -> Bool
kpss_stat(x) -> Float64
```

`ndiffs` and `nsdiffs` are forecast's functions with `test = "kpss"` and `test = "seas"`; `seasonal_strength` is `seas.heuristic()`, which first fills missing values with `na_interp`, forecast's `na.interp()` (linear interpolation, or a robust STL decomposition for seasonal series); `is_constant` is forecast's `is.constant()` (a mean relative difference of at most 1.5·10⁻⁸). As in R, `seasonal_strength` throws an `ArgumentError` for at most two seasonal periods, `na_interp` for fewer than two observed values, and a strength of 0/0 is NaN; `nsdiffs` then warns and uses no seasonal difference.

### Panels: `panelauto`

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

### Results of `panelauto`

```julia
as_data_frame(x) -> DataFrame
summarize(x) -> NamedTuple
panelauto_heterogeneity(x) -> DataFrame
panelauto_forecast(x, h = 1; level = 95) -> DataFrame
```

`as_data_frame` gives one row per series: `label`, `variable`, the grouping dimensions (renamed `group_<name>` if they clash with an output column), `class`, `p`, `d`, `q`, `P`, `D`, `Q`, `period`, `constant`, `loglik`, `aic`, `aicc`, `bic`, `nobs`, `ncoef` (number of coefficients without σ²), for ETS fits `error_type`, `trend`, `damped`, `season`, `m`, `alpha`, `beta`, `gamma`, `phi`, `sigma2`, and `error` (the message of a failed estimation). `summarize` returns `models` and `heterogeneity`. `panelauto_heterogeneity` gives, for every variable and order or ETS component, `series`, `distinct`, `mode`, `modal_share`, `mean` and `sd`. `panelauto_forecast` gives `variable`, the grouping dimensions, `step`, `time` (`missing` with `reverse = true`), `mean`, `lower` and `upper`.

### R's `optim()`: `optim`

```julia
optim(par, fn; method = "BFGS", hessian = false, maxit = nothing,
      parscale = nothing, ndeps = nothing, reltol = √eps(), abstol = -Inf)
```

The BFGS (`vmmin`) and Nelder–Mead (`nmmin`) minimizers of R with numerical gradients and `optimhess()`; returns a named tuple `(par, value, convergence, fncount, grcount, hessian)`.

## Warnings and Troubleshooting

### Warnings

| Message | Meaning |
|---|---|
| *possible convergence problem: optim gave code = 1* | BFGS reached its iteration limit in `arima()` (suppressed inside `auto_arima`, as R's `suppressWarnings()`). |
| *some AR parameters were fixed: setting transform_pars = false* | `fixed` contains AR coefficients, which cannot be transformed. |
| *Stepwise search was stopped early due to reaching the model number limit* | `nmodels` was reached; increase it or use `stepwise = false`. |
| *Unequally spaced values of '…' in group …; the series is treated as equally spaced.* | `gaps = "warn"` found gaps; use `gaps = "fill"` or `time_step`. |
| *Estimation failed for variable=…: …* | `on_error = "warn"`: the record keeps the message in `:error`. |

### Errors (`PanelAutoError`)

| Message | Cause and remedy |
|---|---|
| *No suitable ARIMA model found* | every model was rejected (roots, variances, failed fits); try `approximation = false`, other `max_*` or `d`/`D`. |
| *All data are missing*, *Not enough data to proceed* | the series is empty after removing missing values or differencing. |
| *xreg is rank deficient* | the regressors (with an intercept) are collinear. |
| *non-stationary AR part from CSS* | thrown by `arima` with `method = "CSS-ML"`; inside `auto_arima` the model is rejected. Use `method = "ML"` for a single fit. |
| *system is computationally singular* | the Hessian is singular; the model is over-parameterized. |
| *not enough observations* (`ets`) | n ≤ number of parameters + 4; R falls back to `HoltWinters()`, PanelAuto.jl does not. |
| *Nonseasonal data*, *Frequency too high*, *Forbidden model combination*, *Inappropriate model for data with negative or zero values*, *the series is constant* | invalid `model` for the data in `ets`. |
| *Each combination of dimension variables must identify a unique observation.* | duplicate keys in `panelauto`. |
| *… fall in the same period or between periods, so gaps = "fill" cannot place them on a grid.* | the time values are not on a grid of `time_step`. |
| *The models were dropped (keep_models = false).* | `panelauto_forecast` needs the models. |

**Speed.** The first call of a session compiles the package (time to first result). Seasonal series with large m are slow in exact ML, as in R; `approximation = true` speeds up the search.

## Correspondence with R, Python and Stata

| Reference | PanelAuto.jl 1.0.0 |
|---|---|
| `auto.arima()` (forecast 9.0.2) on AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop | the same model and constant, AICc identical to 10⁻⁷ |
| `ets()` on the same 11 series | the same model, AICc identical to 10⁻⁷ |
| `rpanelauto::panelauto()` 1.2.0 (Grunfeld) | models, criteria, heterogeneity, forecasts and backcasts identical |
| pypanelauto 1.0.0 | identical results |
| Stata `arimaauto, r`, `etsauto`, `xtarimau, r`, `xtetsu` | the same models; criteria within about 10⁻³ (Stata's own optimizer) |

These results are asserted by the test suite (`julia --project test/runtests.jl`).

## Limitations

- Only the default tests of `auto.arima()` (KPSS, seasonal strength) are implemented; Box–Cox transformations and parallel search are not.
- `ets`: missing values, too few observations (n ≤ #parameters + 4) and constant series throw an error; models with a multiplicative trend have point forecasts only.
- `panelauto` estimates the panels sequentially (R's `parallel_panels` is not available; `progress = true` reports the groups) and measures time in the units of the time dimension.

## What's New in 1.0.0

The first release, the Julia implementation of pypanelauto 1.0.0:

- `auto_arima`, `arima`, `forecast_arima`: R's `auto.arima()`, `stats::arima()` and `forecast.Arima()`, with R's Kalman filter, CSS, parameter transforms and `optim()` minimizers.
- `ets`, `forecast_ets`: R's `ets()` and `forecast.ets()`.
- `ndiffs`, `nsdiffs`, `seasonal_strength`, `na_interp`, `is_constant`, `kpss_stat`.
- `panelauto`, `as_data_frame`, `summarize`, `panelauto_heterogeneity`, `panelauto_forecast`: rpanelauto 1.2.0 in Julia.

See [CHANGELOG.md](https://github.com/econcz/PanelAuto.jl/blob/main/CHANGELOG.md).

## Citing

Bolotov, I. (2026). *PanelAuto.jl: Automatic ARIMA and Exponential Smoothing Estimation in Time Series and Multidimensional Panels*. Julia package version 1.0.0. <https://github.com/econcz/PanelAuto.jl>

## Acknowledgments

The port of the R sources (stats::arima, optim, forecast's auto.arima and ets) — code, tests and documentation — was prepared with the assistance of Claude (Anthropic), an AI assistant.

## Bibliography

- Cleveland, R. B., Cleveland, W. S., McRae, J. E., & Terpenning, I. (1990). STL: A seasonal-trend decomposition procedure based on loess. *Journal of Official Statistics*, 6(1), 3–73.
- Gardner, G., Harvey, A. C., & Phillips, G. D. A. (1980). Algorithm AS 154. *Applied Statistics*, 29, 311–322.
- Hyndman, R. J., Koehler, A. B., Ord, J. K., & Snyder, R. D. (2008). *Forecasting with Exponential Smoothing: The State Space Approach*. Springer.
- Hyndman, R. J., & Khandakar, Y. (2008). Automatic time series forecasting: the forecast package for R. *Journal of Statistical Software*, 27(3), 1–22.
- Kwiatkowski, D., Phillips, P. C. B., Schmidt, P., & Shin, Y. (1992). Testing the null hypothesis of stationarity against the alternative of a unit root. *Journal of Econometrics*, 54, 159–178.

## License

MIT © Ilya Bolotov. See [LICENSE](LICENSE).
