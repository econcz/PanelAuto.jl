# PanelAuto.jl — Automatic ARIMA and Exponential Smoothing in Time Series and Panels

**PanelAuto.jl** brings the automatic time-series estimators of the R package [forecast](https://cran.r-project.org/package=forecast) to Julia and applies them to every series of a multidimensional panel. `auto_arima` is the Hyndman–Khandakar (2008) algorithm of `auto.arima()`, and `ets` selects the best exponential smoothing state space model ETS(E,T,S) of Hyndman et al. (2002, 2008), as `ets()` does. Both are ported line by line from R, together with the routines they rest on: R's `stats::arima()` (the Kalman-filter likelihood of Gardner, Harvey and Phillips, 1980, and the conditional sum of squares), the BFGS and Nelder–Mead minimizers of R's `optim()`, the KPSS test and the STL decomposition. The selected models, criteria and forecasts are therefore those of R (see [Correspondence with R, Python and Stata](versions.md)). `panelauto` estimates every series of a panel (a `DataFrame` in long format) and collects one table of the selected models, the dispersion of their orders or components across the panels, and forecasts or backcasts of all series. All calculations use `Float64` precision.

**Version of the R package forecast.** Version 1.2.0 corresponds to `auto.arima()` and `ets()` of forecast 9.1.0 (CRAN, December 10, 2026); version 1.1.0 corresponded to forecast 9.0.x. It is the Julia implementation of [pypanelauto](https://github.com/econcz/pypanelauto) 1.2.0 and corresponds to [rpanelauto](https://github.com/econcz/rpanelauto) 1.1.0 used with it and to the Stata commands `arimaauto` (option `r`), `etsauto`, [`xtarimau`](https://github.com/econcz/stata-xtarimau) and [`xtetsu`](https://github.com/econcz/stata-xtetsu). To reverse time series and estimate models on the reversed data, see [PanelRev.jl](https://github.com/econcz/PanelRev.jl) (R: [rpanelrev](https://github.com/econcz/rpanelrev), Python: [pypanelrev](https://github.com/econcz/pypanelrev), Stata: [`xtrevu`](https://github.com/econcz/stata-xtrevu)). Changes between versions are listed in [CHANGELOG.md](https://github.com/econcz/PanelAuto.jl/blob/main/CHANGELOG.md).

## Installation

```julia
using Pkg
Pkg.add("PanelAuto")
Pkg.add(["DataFrames", "DelimitedFiles"])  # for the examples
```

The package requires Julia ≥ 1.10 and depends on DataFrames.jl and SpecialFunctions.jl (and the standard libraries LinearAlgebra, Statistics, Dates, Logging and Serialization).

## Quick Start

Fit a seasonal model to the monthly AirPassengers data shipped with the package:

```julia
using PanelAuto, DelimitedFiles

file = joinpath(pkgdir(PanelAuto), "test", "data", "air.csv")
air = vec(readdlm(file, ',', Float64; skipstart = 1))
fit = auto_arima(air; m = 12)
arima_string(fit)  # "ARIMA(2,1,1)(0,1,0)[12]"
```

See the [worked examples](examples.md), [user reference](reference.md) and [API](api.md).
