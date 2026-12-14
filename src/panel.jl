################################################################################
# panelauto() of the R package rpanelauto (1.1.0) and Stata's xtarimau /
# xtetsu: an automatic estimator applied to every time series of a panel, one
# table of the selected models, the dispersion of their orders or components,
# and forecasts of all series
################################################################################

const ETS_COLUMNS = [:error_type, :trend, :damped, :season, :m, :alpha,
                     :beta, :gamma, :phi, :sigma2]

"""
    PanelAutoResult

The result of [`panelauto`](@ref): `data` (the transformed data), `models`
(an ordered vector of `label => record` pairs; a record has `:variable`,
`:group`, `:model`, `:error`) and `info` (the attributes of the panel).
"""
struct PanelAutoResult
    data::DataFrame
    models::Vector{Pair{String, Dict{Symbol, Any}}}
    info::Dict{Symbol, Any}
end

function Base.show(io::IO, x::PanelAutoResult)
    failed = count(r -> r.second[:error] !== nothing, x.models)
    print(io, "panelauto: ", length(x.models), " model(s) in ",
          x.info[:groups], " group(s) along '", x.info[:time_dimension], "'",
          x.info[:reverse] ? " (in reverse time order)" : "")
    failed > 0 && print(io, "\n  failed estimations: ", failed)
    print(io, "\n  use summarize() for the best models and ",
          "panelauto_forecast() for forecasts")
end

_accepts(f, name::Symbol) =
    any(m -> name in Base.kwarg_decl(m), methods(f))

# positions of the time values on a grid of whole steps (1-based), the step,
# and whether the series is irregular or off the grid
function _time_positions(t::AbstractVector, time_step, frequency::Integer = 1)
    # dates at a calendar frequency (1, 4, 12) are counted in calendar years,
    # quarters or months, as R's ts does (the step is then Dates.Month(k))
    if t[1] isa Dates.TimeType && time_step === nothing && frequency in (1, 4, 12)
        months = 12 ÷ frequency
        idx = [(Dates.year(x) * 12 + Dates.month(x) - 1) ÷ months for x in t]
        if allunique(idx)
            return idx .- idx[1] .+ 1, Dates.Month(months), any(diff(idx) .!= 1),
                   false
        end
    end
    v = t[1] isa Dates.TimeType ? Float64.(Dates.value.(t)) : Float64.(t)
    length(v) == 1 && return [1], (time_step === nothing ? 1.0 : time_step),
                             false, false
    step = time_step === nothing ? minimum(diff(v)) : Float64(time_step)
    step <= 0 && throw(PanelAutoError("time values must be increasing"))
    idx  = (v .- v[1]) ./ step
    off  = any(abs.(idx .- round.(idx)) .> 1e-8)
    irregular = any(abs.(diff(idx) .- 1) .> 1e-8) || off
    round.(Int, idx) .+ 1, step, irregular, off
end

"""
    panelauto(data, vars, dimensions; estimate = auto_arima, frequency = 1,
              preestimation = nothing, postestimation = nothing,
              gaps = "warn", time_step = nothing, on_error = "stop",
              reverse = false, keep_models = true, save = nothing, kwargs...)

Apply an automatic estimator to every time series of a panel in long format.
The last element of `dimensions` is the time dimension, the others define the
panels. `estimate` is a function of a series (a `Vector{Float64}`, missing
values as `NaN`); if it has a keyword argument `m`, the `frequency` is passed
to it (`auto_arima`, `ets`). `preestimation(data)` returns the transformed
data of a group; `postestimation(data, model[; variable])` returns a named
tuple or `Dict` with `data` and `model`. `gaps` handles unequally spaced
times (warn, stop or fill with `NaN`), `on_error` a failing series (stop,
warn or skip), `reverse` estimates in reverse time order (backcasts), `progress` reports
the number of estimated groups.
Further keyword arguments are passed to `estimate`.

# Examples

Examples 6 and 7 of Stata's `xtarimau` and Example 6 of `xtetsu`, on the
Grunfeld data (`test/data/grunfeld.csv` of the repository):

```julia
using PanelAuto, DataFrames, DelimitedFiles
M, _ = readdlm(joinpath(pkgdir(PanelAuto), "test", "data", "grunfeld.csv"), ','; header = true)
d  = DataFrame(company = Int.(M[:, 1]), year = Int.(M[:, 2]),
               invest = Float64.(M[:, 3]), mvalue = Float64.(M[:, 4]))
d3 = d[d.company .<= 3, :]

# xtarimau invest if company <= 3, r forecast(2) heterogeneity
r = panelauto(d3, "invest", ["company", "year"])
as_data_frame(r).aicc            # 240.115, 234.516, 185.175
panelauto_forecast(r, 2)         # firm 1, 1955: 1548.23 [1309.62, 1786.84]
panelauto_heterogeneity(r)

# xtarimau invest if company <= 3, r reverse forecast(1)
b = panelauto(d3, "invest", ["company", "year"]; reverse = true)
panelauto_forecast(b, 1)         # firm 1, 1934: 256.07 [17.46, 494.68]

# xtarimau mvalue, r ic(bic): further keywords go to the estimator
m = panelauto(d, "mvalue", ["company", "year"]; ic = "bic")

# xtetsu invest if company <= 3, forecast(2)
e = panelauto(d3, "invest", ["company", "year"]; estimate = ets)
as_data_frame(e).aicc            # 254.632, 254.170, 202.200
```
"""
function panelauto(data::DataFrame, vars, dimensions; estimate = auto_arima,
                   frequency::Integer = 1, preestimation = nothing,
                   postestimation = nothing, gaps::AbstractString = "warn",
                   time_step = nothing, on_error::AbstractString = "stop",
                   reverse::Bool = false, progress::Bool = false,
                   keep_models::Bool = true,
                   save = nothing, kwargs...)
    nrow(data) == 0 && throw(PanelAutoError("'data' must be a non-empty data frame."))
    vars       = vars isa AbstractString || vars isa Symbol ? [String(vars)] :
                 String.(collect(vars))
    dimensions = dimensions isa AbstractString || dimensions isa Symbol ?
                 [String(dimensions)] : String.(collect(dimensions))
    (isempty(vars) || !allunique(vars)) &&
        throw(PanelAutoError("'vars' must be unique variable names."))
    (isempty(dimensions) || !allunique(dimensions)) &&
        throw(PanelAutoError("'dimensions' must be unique variable names."))
    miss = setdiff(vcat(vars, dimensions), names(data))
    isempty(miss) || throw(PanelAutoError("Variables not found in 'data': " *
                                          join(miss, ", ") * "."))
    isempty(intersect(vars, dimensions)) ||
        throw(PanelAutoError("Variables in 'vars' cannot also be dimension variables."))
    for v in vars
        eltype(data[!, v]) <: Union{Missing, Real} ||
            throw(PanelAutoError("Variables in 'vars' must be numeric: $v."))
    end
    any(c -> any(ismissing, data[!, c]), dimensions) &&
        throw(PanelAutoError("Missing values are not permitted in dimension variables."))
    nrow(unique(data[!, dimensions])) == nrow(data) ||
        throw(PanelAutoError("Each combination of dimension variables " *
            "must identify a unique observation."))
    gaps in ("warn", "stop", "fill") ||
        throw(PanelAutoError("'gaps' must be \"warn\", \"stop\" or \"fill\"."))
    on_error in ("stop", "warn", "skip") ||
        throw(PanelAutoError("'on_error' must be \"stop\", \"warn\" or \"skip\"."))
    frequency > 0 || throw(PanelAutoError("'frequency' must be positive."))
    pass_m   = _accepts(estimate, :m) && !haskey(kwargs, :m)
    post_var = postestimation !== nothing && _accepts(postestimation, :variable)
    tdim     = dimensions[end]
    gdims    = dimensions[1:end-1]
    result   = copy(data)
    models   = Pair{String, Dict{Symbol, Any}}[]
    idx_all  = collect(1:nrow(data))
    groups   = if isempty(gdims)
        [idx_all]
    else
        gdf = groupby(hcat(DataFrame(_row = idx_all), data[!, gdims]),
                      gdims; sort = true)
        [collect(g._row) for g in gdf]
    end
    for (gi, rows0) in enumerate(groups)
        rows = rows0[sortperm(data[rows0, tdim])]
        gvals = isempty(gdims) ? Dict{String, Any}() :
                Dict{String, Any}(c => data[rows[1], c] for c in gdims)
        glabel = ["$c=$(gvals[c])" for c in gdims]
        positions, step, irregular, off = _time_positions(data[rows, tdim],
                                                          time_step, frequency)
        last_time = data[rows[end], tdim]
        unfillable = off || !allunique(positions)
        if gaps == "fill" && unfillable
            throw(PanelAutoError("Values of '$tdim'" *
                (isempty(glabel) ? "" : " in group " * join(glabel, ", ")) *
                " fall in the same period or between periods, so " *
                "gaps = \"fill\" cannot place them on a grid."))
        end
        if irregular && gaps != "fill"
            text = "Unequally spaced values of '$tdim'" *
                   (isempty(glabel) ? "" : " in group " * join(glabel, ", "))
            gaps == "stop" &&
                throw(PanelAutoError(text * ". Use gaps = \"warn\" or \"fill\"."))
            @warn text * "; the series is treated as equally spaced."
        end
        if reverse
            rows      = Base.reverse(rows)
            positions = maximum(positions) + 1 .- Base.reverse(positions)
        end
        gdata    = data[rows, :]
        original = gdata[!, dimensions]
        if preestimation !== nothing
            gdata = preestimation(gdata)
            (gdata isa DataFrame && nrow(gdata) == length(rows)) ||
                throw(PanelAutoError("'preestimation' must return a data " *
                    "frame with the same observations."))
            isequal(gdata[!, dimensions], original) ||
                throw(PanelAutoError("'preestimation' must not modify " *
                    "the dimension variables."))
        end
        for variable in vars
            values = Float64.(coalesce.(gdata[!, variable], NaN))
            if irregular && gaps == "fill"
                filled = fill(NaN, maximum(positions))
                filled[positions] .= values
                values = filled
            end
            label = join(vcat("variable=$variable", glabel), ";")
            # distinct groups may print alike (e.g. 1 and "1"): keep both
            base, k = label, 1
            while any(p -> first(p) == label, models)
                k    += 1
                label = "$base#$k"
            end
            model = try
                pass_m ? estimate(values; m = frequency, kwargs...) :
                         estimate(values; kwargs...)
            catch e
                on_error == "stop" && rethrow()
                on_error == "skip" && continue
                msg = e isa PanelAutoError ? e.message : sprint(showerror, e)
                @warn "Estimation failed for $label: $msg"
                push!(models, label => Dict{Symbol, Any}(:variable => variable,
                      :group => gvals, :model => nothing, :error => msg))
                continue
            end
            if postestimation !== nothing
                out = post_var ? postestimation(gdata, model; variable = variable) :
                                 postestimation(gdata, model)
                od, om = out isa NamedTuple ? (out.data, out.model) :
                         (out["data"], out["model"])
                (nrow(od) == length(rows) && isequal(od[!, dimensions], original)) ||
                    throw(PanelAutoError("'postestimation' must preserve " *
                        "the observations and the dimension variables."))
                gdata, model = od, om
            end
            push!(models, label => Dict{Symbol, Any}(:variable => variable,
                  :group => gvals, :model => model, :error => nothing,
                  :last_time => last_time, :step => step))
        end
        for c in names(gdata)
            if !(c in names(result))
                result[!, c] = Vector{Union{Missing, eltype(gdata[!, c])}}(
                    missing, nrow(result))
            end
            result[!, c] = convert(Vector{Union{Missing, eltype(result[!, c])}},
                                   result[!, c])
            result[rows, c] = gdata[!, c]
        end
        progress && print(stderr, "\rpanelauto: $gi/$(length(groups)) group(s)")
    end
    progress && println(stderr)
    info = Dict{Symbol, Any}(:dimensions => dimensions, :group_dimensions => gdims,
        :time_dimension => tdim, :frequency => frequency, :reverse => reverse,
        :groups => length(groups), :summary => nothing)
    res = PanelAutoResult(result, models, info)
    if !keep_models
        info[:summary] = as_data_frame(res)
        for (_, rec) in models
            rec[:model] = nothing
        end
    end
    save === nothing || Serialization.serialize(save, res)
    res
end

"""
    model_summary(model)

One row of [`as_data_frame`](@ref) for a fitted model (a named tuple).
"""
function model_summary(model)
    row = Dict{Symbol, Any}(:class => model === nothing ? missing :
        string(nameof(typeof(model))), :p => missing, :d => missing,
        :q => missing, :P => missing, :D => missing, :Q => missing,
        :period => missing, :constant => missing, :loglik => missing,
        :aic => missing, :aicc => missing, :bic => missing, :nobs => missing,
        :ncoef => missing, :error_type => missing, :trend => missing,
        :damped => missing, :season => missing, :m => missing,
        :alpha => missing, :beta => missing, :gamma => missing,
        :phi => missing, :sigma2 => missing)
    if model isa ArimaFit && haskey(model, :arma)
        a = model[:arma]
        merge!(row, Dict(:p => a[1], :d => a[6], :q => a[2], :P => a[3],
            :D => a[7], :Q => a[4], :period => a[5],
            :constant => any(in(("intercept", "mean", "drift")),
                             model[:coef_names]),
            :loglik => model[:loglik], :aic => model[:aic],
            :aicc => get(model, :aicc, missing), :bic => get(model, :bic, missing),
            :nobs => model[:nobs], :ncoef => length(model[:coef])))
    elseif model isa EtsFit
        e, t, s, dmp = model[:components]
        nn(v) = v === nothing ? missing : v
        merge!(row, Dict(:loglik => model[:loglik], :aic => model[:aic],
            :aicc => model[:aicc], :bic => model[:bic], :nobs => model[:nobs],
            :ncoef => length(model[:par]), :error_type => e, :trend => t,
            :damped => dmp, :season => s, :m => model[:m],
            :alpha => model[:alpha], :beta => nn(model[:beta]),
            :gamma => nn(model[:gamma]), :phi => nn(model[:phi]),
            :sigma2 => model[:sigma2]))
    end
    row
end

const _SUMMARY_COLUMNS = [:class, :p, :d, :q, :P, :D, :Q, :period, :constant,
                          :loglik, :aic, :aicc, :bic, :nobs, :ncoef]

function _group_name(name::String, reserved)
    while Symbol(name) in reserved
        name = "group_" * name
    end
    Symbol(name)
end

"""
    as_data_frame(x::PanelAutoResult)

One row per series: the variable, the grouping dimensions, the class of the
model, the ARIMA orders p, d, q, P, D, Q and the period, the constant, the
log-likelihood, AIC, AICc, BIC, the numbers of observations and
coefficients, for ETS fits their components and parameters, and the error
message of a failed estimation (Stata's r(models) of xtarimau and xtetsu).
"""
function as_data_frame(x::PanelAutoResult)
    x.info[:summary] === nothing || return x.info[:summary]
    reserved = Set(vcat(:variable, _SUMMARY_COLUMNS, ETS_COLUMNS, :error))
    gcols = [_group_name(g, reserved) for g in x.info[:group_dimensions]]
    df = DataFrame()
    for (label, rec) in x.models
        row = model_summary(rec[:model])
        nt  = vcat([:label => label, :variable => rec[:variable]],
                   [gcols[i] => rec[:group][g] for (i, g) in
                    enumerate(x.info[:group_dimensions])],
                   [c => row[c] for c in _SUMMARY_COLUMNS],
                   [c => row[c] for c in ETS_COLUMNS],
                   [:error => rec[:error] === nothing ? missing : rec[:error]])
        push!(df, NamedTuple(nt); cols = :union, promote = true)
    end
    nrow(df) > 0 && all(ismissing, df.error_type) && select!(df, Not(ETS_COLUMNS))
    df
end

"""
    panelauto_heterogeneity(x::PanelAutoResult)

For every variable and every ARIMA order or ETS component (error_type 1 A,
2 M; trend and season 0 N, 1 A, 2 M; damped 0 or 1, as Stata's xtetsu): the
number of series, of distinct values, the mode and its share, the mean and
the standard deviation.
"""
function panelauto_heterogeneity(x::PanelAutoResult)
    table = as_data_frame(x)
    code(v, d) = ismissing(v) ? missing : d[v]
    orders = Symbol[]
    for o in (:p, :d, :q, :P, :D, :Q, :error_type, :trend, :damped, :season)
        o in propertynames(table) && push!(orders, o)
    end
    out = DataFrame(variable = String[], order = String[], series = Int[],
                    distinct = Int[], mode = Float64[], modal_share = Float64[],
                    mean = Float64[], sd = Float64[])
    for variable in unique(table.variable)
        sub = table[table.variable .== variable, :]
        for o in orders
            col = sub[!, o]
            vals = o === :error_type ? [code(v, Dict("A" => 1, "M" => 2)) for v in col] :
                   o in (:trend, :season) && :error_type in propertynames(table) ?
                       [code(v, Dict("N" => 0, "A" => 1, "M" => 2)) for v in col] :
                   o === :damped ? [ismissing(v) ? missing : Int(v) for v in col] : col
            v = Float64.(collect(skipmissing(vals)))
            isempty(v) && continue
            u   = sort(unique(v))
            cnt = [count(==(w), v) for w in u]
            push!(out, (variable, String(o), length(v), length(u),
                        u[argmax(cnt)], maximum(cnt) / length(v), mean(v),
                        length(v) > 1 ? std(v) : NaN))
        end
    end
    out
end

"""
    summarize(x::PanelAutoResult)

`(models = as_data_frame(x), heterogeneity = panelauto_heterogeneity(x))`.
"""
summarize(x::PanelAutoResult) = (models = as_data_frame(x),
                                 heterogeneity = panelauto_heterogeneity(x))

"""
    panelauto_forecast(x::PanelAutoResult, h = 1; level = 95)

Forecasts of all models `h` periods ahead with prediction intervals at
`level` (R's panelauto_forecast(), Stata's r(forecasts)). With `reverse =
true`, the forecasts are backcasts and `time` is missing.
"""
function panelauto_forecast(x::PanelAutoResult, h::Integer = 1;
                            level::Real = 95)
    h >= 1 || throw(PanelAutoError("'h' must be a positive whole number."))
    0 < level < 100 ||
        throw(PanelAutoError("'level' must be a number between 0 and 100."))
    x.info[:summary] === nothing ||
        throw(PanelAutoError("The models were dropped (keep_models = false)."))
    reserved = Set([:variable, :step, :time, :mean, :lower, :upper])
    gcols = [_group_name(g, reserved) for g in x.info[:group_dimensions]]
    df = DataFrame()
    for (label, rec) in x.models
        model = rec[:model]
        model === nothing && continue
        fc = model isa ArimaFit ? forecast_arima(model, h; level = [level]) :
             model isa EtsFit   ? forecast_ets(model, h; level = [level]) :
             throw(PanelAutoError("Forecasting failed for $label: no forecast method."))
        times = if x.info[:reverse]
            fill(missing, h)
        elseif rec[:step] isa Dates.Month          # calendar periods
            [rec[:last_time] + rec[:step] * k for k in 1:h]
        elseif rec[:last_time] isa Dates.TimeType
            [rec[:last_time] + typeof(rec[:last_time] - rec[:last_time])(
                round(Int, rec[:step] * k)) for k in 1:h]
        else
            [rec[:last_time] + rec[:step] * k for k in 1:h]
        end
        for k in 1:h
            nt = vcat([:variable => rec[:variable]],
                      [gcols[i] => rec[:group][g] for (i, g) in
                       enumerate(x.info[:group_dimensions])],
                      [:step => k, :time => times[k], :mean => fc.mean[k],
                       :lower => fc.lower[k, 1], :upper => fc.upper[k, 1]])
            push!(df, NamedTuple(nt); cols = :union, promote = true)
        end
    end
    nrow(df) > 0 && (df.step = Int.(df.step))
    df
end
