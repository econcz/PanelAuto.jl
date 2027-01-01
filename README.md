# PanelAuto.jl — Automatic ARIMA and Exponential Smoothing in Time Series and Panels

[![CI](https://github.com/econcz/PanelAuto.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/econcz/PanelAuto.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/econcz/PanelAuto.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/econcz/PanelAuto.jl)
[![Docs](https://img.shields.io/badge/docs-dev-blue.svg)](https://econcz.github.io/PanelAuto.jl/dev/)

**PanelAuto.jl** selects ARIMA or exponential smoothing models for a single time series or for each series in a panel. Use `auto_arima` or `ets` for one series and `panelauto` to fit a whole panel and forecast by group.

**Version of the R package forecast.** Version 1.2.0 corresponds to `auto.arima()` and `ets()` of forecast 9.1.0 (CRAN, December 10, 2026); version 1.1.0 corresponded to forecast 9.0.x.

## Installation

In Julia 1.10 or later:

```julia
using Pkg
Pkg.add("PanelAuto")
Pkg.add("DelimitedFiles")  # for the example
```

Alternatively, run `conda install -c ilyabolotov julia-panelauto`, start Julia from that environment and add the source to your project:

```julia
using Pkg
p = joinpath(ENV["CONDA_PREFIX"], "share", "julia", "panelauto")
Pkg.develop([PackageSpec(path = joinpath(p, x)) for x in ["PanelAuto"]])
```

## Example

Fit a seasonal model to the monthly AirPassengers data shipped with the package:

```julia
using PanelAuto, DelimitedFiles

file = joinpath(pkgdir(PanelAuto), "test", "data", "air.csv")
air = vec(readdlm(file, ',', Float64; skipstart = 1))
fit = auto_arima(air; m = 12)
arima_string(fit)  # "ARIMA(2,1,1)(0,1,0)[12]"
```

## Documentation

[Manual](https://econcz.github.io/PanelAuto.jl/dev/) · [Examples](https://econcz.github.io/PanelAuto.jl/dev/examples/) · [User reference](https://econcz.github.io/PanelAuto.jl/dev/reference/) · [API](https://econcz.github.io/PanelAuto.jl/dev/api/) · [Citation and license](https://econcz.github.io/PanelAuto.jl/dev/citing/)

## Other Languages

The same panel wrapper is available in R ([rpanelauto](https://github.com/econcz/rpanelauto)), Python ([pypanelauto](https://github.com/econcz/pypanelauto)) and Stata ([`xtarimau`](https://github.com/econcz/stata-xtarimau) and [`xtetsu`](https://github.com/econcz/stata-xtetsu), which run [`arimaauto`](https://github.com/econcz/stata-arimaauto) and [`etsauto`](https://github.com/econcz/stata-etsauto) in every panel).

## Citing

Bolotov, I. (2026). *PanelAuto.jl: Automatic ARIMA and Exponential Smoothing Estimation in Time Series and Multidimensional Panels*. Julia package. <https://github.com/econcz/PanelAuto.jl>

Please also name the version you used (`pkgversion(PanelAuto)`). The references to the methods are on the page [Citation and license](https://econcz.github.io/PanelAuto.jl/dev/citing/).

## License

MIT © Ilya Bolotov. See [LICENSE](LICENSE).
