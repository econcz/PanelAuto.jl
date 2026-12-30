# How PanelAuto Works

## In Plain Terms

A seasonal ARIMA model describes a time series by how many times it has to be differenced to become stationary (d regular and D seasonal differences), how the differenced series depends on its own past values (the autoregressive orders p and P) and on past shocks (the moving-average orders q and Q), and whether it has a mean or a drift. An exponential smoothing (ETS) model describes it instead by a level, a trend and a season that are updated by every new observation, with additive or multiplicative errors. Both families contain many candidate models, and choosing among them by hand is slow and subjective.

The automatic procedures of the R package forecast choose a model by rules that have been tested on thousands of series: `auto.arima()` first decides the differencing by statistical tests and then searches the orders by an information criterion, `ets()` fits every admissible exponential smoothing model and keeps the best one. PanelAuto.jl ports both, and `panelauto` applies either (or any other estimator) to every series of a panel: every country, firm or product gets its own model, and the results are gathered in one table.

## Notation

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

## Choosing the Differences

**Seasonal differences (D).** `nsdiffs(test = "seas")`: if n > 2m, the series is decomposed by STL (`mstl()` = `stl(s.window = 11)`, two inner loess iterations, Cleveland et al., 1990) into trend, season S and remainder R, and one seasonal difference is taken if the seasonal strength max(0, min(1, 1 − var(R) / var(R + S))) exceeds 0.64. The STL smoother is a port of R's `stl.f` (`stless`, `stlest`, `stlss`, `stlma`). With regressors, the test is run on the residuals of the regression of y on them.

**Regular differences (d).** `ndiffs(test = "kpss")`: the KPSS statistic of the level-stationarity test with the lag truncation trunc(3√n / 13) (`urca::ur.kpss(type = "mu")`) is compared with the critical values 0.347, 0.463, 0.574 and 0.739; its p-value is interpolated in (0.10, 0.05, 0.025, 0.01). While p < 0.05 and d < 2, the series is differenced once more. The test runs on the seasonally differenced series. A constant series needs no difference.

## Fitting One Model

Every model is fitted as R's `stats::arima()` does, by **CSS-ML**:

1. **Conditional sum of squares.** The parameters minimizing ½ log(Σ e_t² / n_used) over t > n_cond (n_cond = p + mP + d + mD) are found by R's BFGS minimizer `vmmin` (at most 100 iterations, relative tolerance √ε, numerical gradients with steps 10⁻³, parameters scaled by `parscale`, i.e. 1 for ARMA terms and 10 standard errors of the initial regression for the regression terms).
2. **Exact maximum likelihood.** Starting from the CSS estimates (rejected if their AR part is non-stationary), the Gaussian likelihood is computed by the Kalman filter of Gardner, Harvey and Phillips (1980) (`ARIMA_Like`; initial state covariance of the stationary part by `getQ0`, diffuse prior κ = 10⁶ for the differenced states) and maximized by BFGS over the transformed AR parameters (Jones, 1980: tanh and the Durbin–Levinson recursion, so that the AR part stays stationary). MA polynomials with roots inside the unit circle are inverted (`maInvert`).
3. **Coefficient covariance.** The numerical Hessian of `optimhess()` gives var(β̂) = A (H · n_used)⁻¹ Aᵀ with the Jacobian A of the AR transformation; a singular Hessian (reciprocal condition number below ε) makes the fit fail, as `solve()` does in R.

A mean (d + D = 0) is an intercept, a drift (d + D = 1) a regression on t = 1, …, n; with other regressors, the model is a regression with ARIMA errors whose regressors are differenced together with y.

## Information Criteria and Rejected Models

With k = number of estimated coefficients + 1 and n* = n − d − mD:

| Criterion | Formula |
|---|---|
| AIC | −2L + 2k |
| AICc | AIC + 2k(k + 1) / (n* − k − 1) |
| BIC | AIC + k (log n* − 2) |

With `approximation = true` (default for n > 150 or m > 12), the search uses the CSS fits with AIC = offset + n* log σ²_CSS + 2k, where the offset −2L − n log σ² comes from the ML fit of the model without ARMA terms. A model is **rejected** (criterion = Inf) if its fit fails, if its AR or MA polynomial has a root of modulus below 1.01, or if a coefficient variance is not positive (`checkarima()`). After a fit is accepted, σ² is replaced by the unbiased Σe² / (n* − k + 1), which is used by the forecasts.

## The Stepwise Search

| Step | Models |
|---|---|
| start | ARIMA(2,d,2)(1,D,1), (0,d,0)(0,D,0), (1,d,0)(1,D,0), (0,d,1)(0,D,1) with the constant of d + D, and (0,d,0)(0,D,0) without it; if the last one is the best, the search goes on without the constant (for n < 10: at most order 1, no seasonal terms) |
| neighbors, in this order | P − 1, Q − 1, P + 1, Q + 1, (P − 1, Q − 1), (P − 1, Q + 1), (P + 1, Q − 1), (P + 1, Q + 1), p − 1, q − 1, p + 1, q + 1, (p − 1, q − 1), (p − 1, q + 1), (p + 1, q − 1), (p + 1, q + 1) |
| move | to the first neighbor that improves the criterion; then start again from it |
| constant | if no neighbor improves, the model with the constant switched (if allowed) |
| stop | when no model improves or 94 models (`nmodels`) have been fitted |
| limits | p, q ≤ 5 and ≤ n/3; P, Q ≤ 2 and ≤ n/(3m); p, q < m in seasonal models |

Models fitted before are not fitted again. With `stepwise = false`, all models with p + q + P + Q ≤ 5 (`max_order`) are fitted, with and without the constant. With the approximation, the models are refitted by ML in the order of their approximate criteria until one is accepted.

## Exponential Smoothing

| Component | Additive | Multiplicative |
|---|---|---|
| error | y_t = μ_t + ε_t | y_t = μ_t (1 + ε_t) |
| trend N, A, Ad, M, Md | ℓ_{t−1}, ℓ_{t−1} + b_{t−1}, ℓ_{t−1} + φb_{t−1} | ℓ_{t−1} b_{t−1}, ℓ_{t−1} b_{t−1}^φ |
| season | μ_t + s_{t−m} | μ_t · s_{t−m} |

The states are updated by α, β, γ and damped by φ (Hyndman et al., 2008, Table 2.1; `etscalc()`). The **model space** has the errors A and M, the trends N, A, Ad (and M, Md with `allow_multiplicative_trend = true`), the seasons N, A, M, except the models with infinite forecast variance (A error with M trend or season; M error with M trend and A season) unless `restrict = false`; multiplicative components require positive data, seasonal models 2 ≤ m ≤ 24 and n > m. **Initial states** come from `initstate()`: a classical decomposition by centered moving averages (for fewer than three seasons, a regression on a trend and one pair of Fourier terms) and a regression on the first max(10, 2m) seasonally adjusted values. The **likelihood** n log Σε_t² (+ 2 Σ log|μ_t| for multiplicative errors) is minimized over the parameters and the initial states by R's Nelder–Mead `nmmin` (at most 2,000 evaluations) inside the usual bounds (`lower`, `upper`, β < α, γ < 1 − α) and/or the admissible region of the state space model (`bounds`). AIC = L* + 2k, AICc and BIC as above with k = number of parameters and initial states plus one; σ² = Σε² / (n − k + 1).

## Forecasts

**ARIMA** (`forecast_arima`): the Kalman filter is run forward from the last state (`KalmanForecast()`); the forecast variance is the filter's variance times σ², and the intervals are ŷ ± z_{(1+level)/2} · se. Regression terms (mean, drift, `xreg`) are added; future values of `xreg` must be supplied. **ETS** (`forecast_ets`): point forecasts from the last state and analytical variances of the model classes 1–3 of Hyndman et al. (2008) (`class1()`, `class2()`, `class3()`); models with a multiplicative trend have point forecasts only.

## Panels: `panelauto`

`panelauto(data, vars, dimensions; estimate)` takes a `DataFrame` in long format; the last of `dimensions` is the time dimension, the others define the panels. For every group and variable:

1. the observations are ordered by time and their spacing is checked: the step is `time_step` or the smallest difference; unequally spaced values warn and are treated as equally spaced (`gaps = "warn"`), stop (`"stop"`) or are filled with `NaN` in the missing periods (`"fill"`);
2. with `reverse = true`, the series is reversed (its forecasts are backcasts);
3. `preestimation(data)` transforms the data of the group;
4. `estimate(series; kwargs...)` is called (by default `auto_arima`; if `estimate` has a keyword argument `m`, the `frequency` is passed to it); a failure stops (`on_error = "stop"`), is kept with its message (`"warn"`) or is skipped (`"skip"`);
5. `postestimation(data, model[; variable])` may add variables (e.g. fitted values), which are collected in the result.

`as_data_frame`, `panelauto_heterogeneity` and `panelauto_forecast` read the result.
