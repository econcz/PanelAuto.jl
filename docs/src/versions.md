# Correspondence with R, Python and Stata

Version 1.2.0 corresponds to `auto.arima()` and `ets()` of the R package forecast 9.1.0 (CRAN, December 10, 2026).

| Reference | PanelAuto.jl 1.2.0 |
|---|---|
| `auto.arima()` (forecast 9.1.0) on AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop | the same model and constant, AICc identical to 10⁻⁷ |
| `ets()` on the same 11 series | the same model, AICc identical to 10⁻⁷ |
| `rpanelauto::panelauto()` 1.1.0 (Grunfeld) | models, criteria, heterogeneity, forecasts and backcasts identical |
| pypanelauto 1.2.0 | the same results except for rounding |
| Stata `arimaauto, r`, `etsauto`, `xtarimau, r`, `xtetsu` | the same models in 105 annual, quarterly and monthly series; the criteria agree within 10⁻⁷ and the forecasts within 10⁻⁵ (relative) |

These results are asserted by the test suite (`julia --project test/runtests.jl`).

## What's New in 1.2.0

Version 1.2.0 follows forecast 9.1.0:

- `auto_arima`: the stepwise search goes on without a constant if the null model without one is the best starting model, so another model can be selected.
- `forecast_ets`: corrected forecasts and intervals of ETS(M,Ad,M) and of damped multiplicative trends, and corrected intervals of ETS(A,N,A) and ETS(M,N,A) more than one season ahead.
- `truncate` applies to all models of the search, as in R.
- `ets` reports the period of the data in `:m` also for models without a season, as R.
- `ets` accepts missing values, constant series and very short series and gives the models of R.

Version 1.1.0 was the first release, the Julia implementation of pypanelauto 1.1.0:

- `auto_arima`, `arima`, `forecast_arima`: R's `auto.arima()`, `stats::arima()` and `forecast.Arima()`, with R's Kalman filter, CSS, parameter transforms and `optim()` minimizers.
- `ets`, `forecast_ets`: R's `ets()` and `forecast.ets()`.
- `ndiffs`, `nsdiffs`, `seasonal_strength`, `na_interp`, `is_constant`, `kpss_stat`.
- `panelauto`, `as_data_frame`, `summarize`, `panelauto_heterogeneity`, `panelauto_forecast`: rpanelauto 1.1.0 in Julia.

See [CHANGELOG.md](https://github.com/econcz/PanelAuto.jl/blob/main/CHANGELOG.md).
