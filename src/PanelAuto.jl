"""
    PanelAuto

Automatic estimation on time series in multidimensional panels: the
`auto.arima()` (Hyndman and Khandakar, 2008) and `ets()` (Hyndman et al.,
2002, 2008) algorithms of the R package forecast, ported with R's own
`arima()` likelihood and `optim()` minimizers, and a panel wrapper that
applies them to every series of a panel.

Version 1.2.0 corresponds to the R package forecast 9.1.0. It is the Julia
implementation of pypanelauto 1.2.0 and corresponds to rpanelauto 1.1.0 and
to Stata's arimaauto (option r), etsauto, xtarimau and xtetsu; see
[`auto_arima`](@ref), [`ets`](@ref), [`arima`](@ref), [`panelauto`](@ref),
[`as_data_frame`](@ref), [`panelauto_heterogeneity`](@ref) and
[`panelauto_forecast`](@ref).
"""
module PanelAuto

using LinearAlgebra
using Statistics
using DataFrames
import Dates
import Logging
import Serialization
import SpecialFunctions: erfinv

export PanelAutoError, ArimaFit, EtsFit, StateSpace, PanelAutoResult,
       arima, arima_string, auto_arima, forecast_arima, ets, forecast_ets,
       ndiffs, nsdiffs, seasonal_strength, na_interp, is_constant, kpss_stat,
       optim,
       panelauto, as_data_frame, panelauto_heterogeneity, panelauto_forecast,
       summarize, as_dict

include("errors.jl")
include("optim.jl")
include("arima.jl")
include("unitroot.jl")
include("autoarima.jl")
include("ets.jl")
include("panel.jl")

end # module PanelAuto
