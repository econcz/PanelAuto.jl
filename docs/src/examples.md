# Examples

Run the examples in order after the [installation steps](index.md). The CSV paths use the installed package directory, so the working directory does not matter.

The examples use AirPassengers (`air`, monthly, 1949–1960) and the Grunfeld investment data (`grunfeld.csv`: ten firms, `company`, `year` 1935–1954, `invest`, `mvalue`, `kstock`; `grunfeld3.csv`: the first three firms and `invest`), shipped as CSV files in `test/data`.

## 1. Quick Example: `auto_arima`

```julia
using PanelAuto, DataFrames, DelimitedFiles

air = vec(readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "air.csv"), ',', Float64; skipstart = 1))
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

## 2. Forecasts: `forecast_arima`

```julia
fc = forecast_arima(fit, 3; level = [80, 95])
fc.mean, fc.lower, fc.upper
```

```text
[445.6349, 420.395, 449.1983]
[430.89 423.085; 403.091 393.93; 429.773 419.489]
[460.38 468.185; 437.699 446.86; 468.624 478.907]
```

## 3. Exponential Smoothing: `ets` and `forecast_ets`

```julia
e = ets(air; m = 12)
e[:method], e[:loglik], e[:aicc]
f = forecast_ets(e, 3)
f.mean, f.upper[:, 2]
```

```text
("ETS(M,Ad,M)", -679.5832, 1400.6384)
([441.7692, 434.0554, 496.523], [475.6823, 475.2616, 551.5492])
```

`e[:models]` lists all estimated models; `model = "MAM"`, `damped = false`, `additive_only = true` or `ic = "bic"` restrict the model space or change the criterion.

## 4. Bulk Search: `stepwise = false`

```julia
b = auto_arima(air; m = 12, stepwise = false, ic = "aic")
arima_string(b), b[:loglik]
```

```text
("ARIMA(2,1,1)(2,1,0)[12]", -502.8292)
```

## 5. Fixed Orders: `arima`

```julia
f5 = arima(air; order = (0, 1, 1), seasonal = (0, 1, 1), period = 12)
f5[:coef], f5[:loglik]                     # [-0.3087, -0.1074], -507.5014
```

`arima` is R's `stats::arima()`: `method = "CSS-ML"` (default), `"ML"` or `"CSS"`, `xreg`, `include_mean`, `fixed` and `init`.

## 6. Differencing Tests

```julia
ndiffs(air), nsdiffs(air, 12), seasonal_strength(air, 12)
```

```text
(1, 1, 0.940672)
```

## 7. Tracing the Search: `trace = true`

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

## 8. A Panel of ARIMA Models: `panelauto`

```julia
M, _ = readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "grunfeld3.csv"), ','; header = true)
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

## 9. A Panel of ETS Models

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

## 10. Backcasting: `reverse = true`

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

## 11. Failing Series: `on_error`

```julia
broken = copy(d)
broken.invest[broken.company .== 2] .= NaN
res = panelauto(broken, "invest", ["company", "year"]; on_error = "warn")
select(as_data_frame(res), :company, :p, :d, :q, :error)
```

A failing series stops (`"stop"`, the default), is kept with its error message (`"warn"`) or is left out (`"skip"`).

## 12. Pre- and Post-Estimation

```julia
function post(data, model; variable)
    data = copy(data)
    data[!, variable * "_fit"] = model[:fitted]
    (data = data, model = model)
end
fit = panelauto(d, "invest", ["company", "year"]; postestimation = post)
first(fit.data, 3)
```

## 13. Regression with ARIMA Errors: `xreg`

```julia
usacc = vec(readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "usacc.csv"), ',', Float64; skipstart = 1))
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

## 14. Gaps in the Time Dimension: `gaps`

```julia
M, _ = readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "grunfeld3.csv"), ','; header = true)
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

## 15. Summaries Only: `keep_models = false`

```julia
k = panelauto(d, "invest", ["company", "year"]; keep_models = false)
as_data_frame(k)                 # available
panelauto_forecast(k, 2)         # PanelAutoError: The models were dropped (keep_models = false).
```

## 16. Fitted Values, Residuals and All ETS Models

```julia
ukgas = vec(readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "ukgas.csv"), ',', Float64; skipstart = 1))
m = ets(ukgas; m = 4)
m[:method], m[:aicc]                     # ("ETS(M,A,M)", 1256.5583)
m[:fitted][1:3], m[:residuals][1:3]      # [166.448, 132.839, 82.44], [-0.0381, -0.0236, 0.0286]
DataFrame(m[:models])                    # all estimated models
```

## 17. The Examples of Stata's `xtarimau` and `xtetsu`

The R-compatible examples of the Stata help files of [`xtarimau`](https://github.com/econcz/stata-xtarimau) (Examples 6 and 7) and [`xtetsu`](https://github.com/econcz/stata-xtetsu) (Examples 5 and 6) use all ten firms of the Grunfeld data (`test/data/grunfeld.csv`). The Stata command is shown in the comment above each call.

```julia
M, _ = readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "grunfeld.csv"), ','; header = true)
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
