# Correspondence with R, Python and Stata

| Reference | PanelAuto.jl 1.1.0 |
|---|---|
| `auto.arima()` (forecast 9.0.2) on AirPassengers, log(AirPassengers), UKgas, lynx, USAccDeaths, WWWusage, nottem, sunspot.year, austres, ldeaths, uspop | the same model and constant, AICc identical to 10⁻⁷ |
| `ets()` on the same 11 series | the same model, AICc identical to 10⁻⁷ |
| `rpanelauto::panelauto()` 1.1.0 (Grunfeld) | models, criteria, heterogeneity, forecasts and backcasts identical |
| pypanelauto 1.1.0 | identical results |
| Stata `arimaauto, r`, `etsauto`, `xtarimau, r`, `xtetsu` | the same models; criteria within about 10⁻³ (Stata's own optimizer) |

These results are asserted by the test suite (`julia --project test/runtests.jl`).

## What's New in 1.1.0

The first release, the Julia implementation of pypanelauto 1.1.0:

- `auto_arima`, `arima`, `forecast_arima`: R's `auto.arima()`, `stats::arima()` and `forecast.Arima()`, with R's Kalman filter, CSS, parameter transforms and `optim()` minimizers.
- `ets`, `forecast_ets`: R's `ets()` and `forecast.ets()`.
- `ndiffs`, `nsdiffs`, `seasonal_strength`, `na_interp`, `is_constant`, `kpss_stat`.
- `panelauto`, `as_data_frame`, `summarize`, `panelauto_heterogeneity`, `panelauto_forecast`: rpanelauto 1.1.0 in Julia.

See [CHANGELOG.md](https://github.com/econcz/PanelAuto.jl/blob/main/CHANGELOG.md).
