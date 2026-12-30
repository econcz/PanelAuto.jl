################################################################################
# ets() of the R package forecast (9.1.0, R/ets.R, R/etsforecast.R and
# src/etscalc.c): the exponential smoothing state space models of Hyndman et
# al. (2002, 2008), their initial states, Nelder-Mead estimation of the
# likelihood, admissibility conditions, model selection and forecasts.
# Error: 1 A, 2 M; trend and season: 0 N, 1 A, 2 M
################################################################################

const _LE = ("A", "M")
const _LT = ("N", "A", "M")

function _fcast(l, b, s, m, trend, season, phi, h)
    f = zeros(h)
    phistar = phipow = phi
    for i in 0:h-1
        f[i + 1] = trend == 0 ? l : trend == 1 ? l + phistar * b :
                   b < 0 ? NaN : l * b^phistar
        j = m - 1 - i
        while j < 0; j += m; end
        season == 1 && (f[i + 1] += s[j + 1])
        season == 2 && (f[i + 1] *= s[j + 1])
        if i < h - 1
            phipow  *= phi
            phistar += abs(phi - 1) < 1e-10 ? 1.0 : phipow
        end
    end
    f
end

# etscalc(): the likelihood n log(sum e^2) (+ 2 sum log|f|), the errors,
# fitted values, states and the multistep mean squared errors
function _etscalc(y, m, x0, err, trend, season, alpha, beta, gamma, phi, nmse)
    n = length(y)
    p = length(x0)
    season == 0 && (m = 1)
    l = x0[1]
    b = trend > 0 ? x0[2] : 0.0
    s = season > 0 ? x0[2 + (trend > 0):end] : Float64[]
    states = fill(NaN, n + 1, p)
    states[1, :] .= x0
    e, fits = fill(NaN, n), fill(NaN, n)
    amse, denom = zeros(nmse), zeros(nmse)
    lik = 0.0; lik2 = 0.0
    for i in 1:n
        oldl, oldb, olds = l, b, copy(s)
        f = _fcast(oldl, oldb, olds, m, trend, season, phi, nmse)
        isnan(f[1]) && return NaN, e, fits, states, amse
        fits[i] = f[1]
        e[i]    = err == 1 ? y[i] - f[1] : (y[i] - f[1]) / f[1]
        for j in 1:nmse
            if i + j - 1 <= n
                denom[j] += 1
                tmp       = isnan(y[i + j - 1]) ? 0.0 : y[i + j - 1] - f[j]
                amse[j]   = (amse[j] * (denom[j] - 1) + tmp * tmp) / denom[j]
            end
        end
        if trend == 0
            q, phib = oldl, 0.0
        elseif trend == 1
            phib = phi * oldb; q = oldl + phib
        elseif abs(phi - 1) < 1e-10
            phib = oldb; q = oldl * oldb
        else
            phib = oldb^phi; q = oldl * phib
        end
        miss = isnan(y[i])
        pp = miss ? q : season == 0 ? y[i] : season == 1 ? y[i] - olds[m] :
             (abs(olds[m]) < 1e-10 ? 1e10 : y[i] / olds[m])
        l = q + alpha * (pp - q)
        if trend > 0
            r = trend == 1 ? l - oldl : (abs(oldl) < 1e-10 ? 1e10 : l / oldl)
            b = phib + (beta / alpha) * (r - phib)
        end
        if season > 0
            t = miss ? olds[m] : season == 1 ? y[i] - q :
                (abs(q) < 1e-10 ? 1e10 : y[i] / q)
            s[1] = olds[m] + gamma * (t - olds[m])
            for j in 2:m; s[j] = olds[j - 1]; end
        end
        states[i + 1, :] .= vcat(l, trend > 0 ? [b] : Float64[], s)
        miss || (lik += e[i] * e[i])
        lik2 += log(abs(f[1]))
    end
    lik = n * log(lik)
    err == 2 && (lik += 2 * lik2)
    lik, e, fits, states, amse
end

# decompose(): classical decomposition by centered moving averages
function _decompose(y, m, mult)
    n = length(y)
    w = isodd(m) ? fill(1.0 / m, m) : vcat(0.5, ones(m - 1), 0.5) ./ m
    k = length(w); o = k ÷ 2
    trend = fill(NaN, n)
    for i in 1:n
        (i + o - (k - 1) < 1 || i + o > n) && continue
        trend[i] = sum(w[j] * y[i + o - (j - 1)] for j in 1:k)
    end
    season = mult ? y ./ trend : y .- trend
    figure = [begin v = filter(!isnan, season[i:m:n]); isempty(v) ? NaN : mean(v) end
              for i in 1:m]
    figure = mult ? figure ./ mean(figure) : figure .- mean(figure)
    [figure[mod(i - 1, m) + 1] for i in 1:n]
end

function _initstate(y, trend, season, m)
    n = length(y)
    if season > 0
        y = na_interp(y, m)
        n < 4 && throw(PanelAutoError("not enough data for a seasonal model"))
        if n < 3m
            t = collect(1.0:n)
            X = hcat(ones(n), t, sin.(2π .* t ./ m), cos.(2π .* t ./ m))
            c = (X' * X) \ (X' * y)
            seasonal = season == 1 ? y .- (c[1] .+ c[2] .* t) :
                                     y ./ (c[1] .+ c[2] .* t)
        else
            seasonal = _decompose(y, m, season == 2)
        end
        seas = reverse(seasonal[2:m])
        if season == 1
            ysa = y .- seasonal
        else
            seas = max.(seas, 0.01)
            sum(seas) > m && (seas = seas ./ sum(seas .+ 0.01))
            ysa = y ./ max.(seasonal, 0.01)
        end
    else
        m = 1; seas = Float64[]; ysa = y
    end
    maxn = min(max(10, 2m), length(ysa))
    # a window with enough observations after leading missing values
    have = findall(!isnan, ysa)
    need = trend == 0 ? 1 : 2
    length(have) < need &&
        throw(PanelAutoError("not enough non-missing observations"; code = 2001))
    have = filter(<=(max(maxn, have[need])), have)
    y0   = ysa[have]
    trend == 0 && return vcat(mean(y0), seas)
    X = hcat(ones(length(have)), Float64.(have))
    c = (X' * X) \ (X' * y0)
    a, sl = c[1], c[2]
    if trend == 1
        l0, b0 = a, sl
        if abs(l0 + b0) < 1e-8
            l0 *= 1 + 0.001; b0 *= 1 - 0.001
        end
    else
        l0 = a + sl
        abs(l0) < 1e-8 && (l0 = 1e-7)
        b0 = (a + 2sl) / l0
        l0 = l0 / b0
        abs(b0) > 1e10 && (b0 = sign(b0) * 1e10)
        if l0 < 1e-8 || b0 < 1e-8
            l0 = max(y0[1], 0.001); b0 = max(y0[2] / y0[1], 0.001)
        end
    end
    vcat(l0, b0, seas)
end

function _initparam(trend, season, damped, lower, upper, m, bounds)
    lo, up = Float64.(collect(lower)), Float64.(collect(upper))
    if bounds == "admissible"
        lo[1:3] .= 0.0; up[1:3] .= 0.001
    end
    alpha = lo[1] + 0.2 * (up[1] - lo[1]) / m
    (alpha > 1 || alpha < 0) && (alpha = lo[1] + 0.002)
    par = [alpha]
    if trend > 0
        up[2] = min(up[2], alpha)
        beta  = lo[2] + 0.1 * (up[2] - lo[2])
        (beta < 0 || beta > alpha) && (beta = alpha - 0.001)
        push!(par, beta)
    end
    if season > 0
        up[3] = min(up[3], 1 - alpha)
        gamma = lo[3] + 0.05 * (up[3] - lo[3])
        (gamma < 0 || gamma > 1 - alpha) && (gamma = 1 - alpha - 0.001)
        push!(par, gamma)
    end
    if damped
        phi = lo[4] + 0.99 * (up[4] - lo[4])
        (phi < 0 || phi > 1) && (phi = up[4] - 0.001)
        push!(par, phi)
    end
    par
end

function _admissible(alpha, beta, gamma, phi, m)
    (phi < 0 || phi > 1 + 1e-8) && return false
    if gamma === nothing
        (alpha < 1 - 1 / phi || alpha > 1 + 1 / phi) && return false
        if beta !== nothing
            (beta < alpha * (phi - 1) || beta > (1 + phi) * (2 - alpha)) &&
                return false
        end
    elseif m > 1
        bb = beta === nothing ? 0.0 : beta
        (gamma < max(1 - 1 / phi - alpha, 0) || gamma > 1 + 1 / phi - alpha) &&
            return false
        alpha < 1 - 1 / phi - gamma * (1 - m + phi + phi * m) / (2 * phi * m) &&
            return false
        bb < -(1 - phi) * (gamma / m + alpha) && return false
        P = vcat(phi * (1 - alpha - gamma), alpha + bb - alpha * phi + gamma - 1,
                 fill(alpha + bb - alpha * phi, m - 2), alpha + bb - phi, 1.0)
        rts = try
            _polyroot(P)
        catch
            return false
        end
        (!isempty(rts) && !(maximum(abs.(rts)) <= 1 + 1e-10)) && return false
    end
    true
end

function _checkparam(alpha, beta, gamma, phi, lower, upper, bounds, m)
    if bounds != "admissible"
        (alpha !== nothing && (alpha < lower[1] || alpha > upper[1])) &&
            return false
        (beta !== nothing && (beta < lower[2] || beta > alpha ||
                              beta > upper[2])) && return false
        (phi !== nothing && (phi < lower[4] || phi > upper[4])) && return false
        (gamma !== nothing && (gamma < lower[3] || gamma > 1 - alpha ||
                               gamma > upper[3])) && return false
    end
    if bounds != "usual"
        _admissible(alpha, beta, gamma, phi === nothing ? 1.0 : phi, m) ||
            return false
    end
    true
end

"""
    EtsFit

A fitted ETS model, the equivalent of R's "ets" object; a `Dict` with
`:method` (e.g. "ETS(M,Ad,M)"), `:components`, `:par`, `:alpha`, `:beta`,
`:gamma`, `:phi`, `:initstate`, `:states`, `:loglik`, `:aic`, `:aicc`, `:bic`,
`:sigma2`, `:mse`, `:amse`, `:fitted`, `:residuals`, `:m`, `:nobs`, `:k`
(parameters and initial states plus one) and `:models` (all estimated
models).
"""
struct EtsFit
    d::Dict{Symbol, Any}
end
Base.getindex(f::EtsFit, k::Symbol) = f.d[k]
Base.setindex!(f::EtsFit, v, k::Symbol) = (f.d[k] = v)
Base.get(f::EtsFit, k::Symbol, default) = get(f.d, k, default)
Base.haskey(f::EtsFit, k::Symbol) = haskey(f.d, k)
Base.getproperty(f::EtsFit, k::Symbol) =
    k === :d ? getfield(f, :d) : getfield(f, :d)[k]
Base.show(io::IO, f::EtsFit) = print(io, "EtsFit(", f[:method], ")")

function _unpack(par, trend, season, damped)
    k = 1
    alpha = par[k]
    beta  = trend > 0 ? par[k += 1] : nothing
    gamma = season > 0 ? par[k += 1] : nothing
    phi   = damped ? par[k += 1] : nothing
    alpha, beta, gamma, phi
end

function _target(par, y, nstate, err, trend, season, damped, lower, upper,
                 bounds, m, nmse)
    alpha, beta, gamma, phi = _unpack(par, trend, season, damped)
    mm = season > 0 ? m : 1
    _checkparam(alpha, beta, gamma, phi, lower, upper, bounds, mm) ||
        return Inf
    np_  = length(par)
    init = Float64.(par[np_-nstate+1:np_])
    if season > 0
        init = vcat(init, mm * (season == 2) - sum(init[2+(trend > 0):nstate]))
        (season == 2 && minimum(init[2+(trend > 0):end]) < 0) && return Inf
    end
    lik = _etscalc(y, mm, init, err, trend, season, alpha,
                   trend > 0 ? beta : 0.0, season > 0 ? gamma : 0.0,
                   damped ? phi : 1.0, nmse)[1]
    isnan(lik) && return Inf
    max(lik, -1e10)
end

function _model(y, err, trend, season, damped, lower, upper, bounds, freq,
                nmse)
    m      = season > 0 ? freq : 1
    ny     = length(y)
    par    = _initparam(trend, season, damped, lower, upper, m, bounds)
    init   = try
        _initstate(y, trend, season, m)
    catch
        return nothing
    end
    nstate = length(init)
    par    = vcat(par, init)
    np_    = length(par)
    np_ >= ny - 1 && return nothing
    fn(p) = _target(p, y, nstate, err, trend, season, damped, lower, upper,
                    bounds, m, nmse)
    par = try
        nmmin(par, fn; maxit = 2000)[1]
    catch
        return nothing
    end
    alpha, beta, gamma, phi = _unpack(par, trend, season, damped)
    init = par[np_-nstate+1:np_]
    season > 0 && (init = vcat(init, m * (season == 2) -
                                     sum(init[2+(trend > 0):nstate])))
    lik, e, fits, states, amse = _etscalc(y, m, init, err, trend, season,
        alpha, trend > 0 ? beta : 0.0, season > 0 ? gamma : 0.0,
        damped ? phi : 1.0, nmse)
    isnan(lik) && return nothing
    npar   = np_ + 1
    aic    = lik + 2npar
    method = "ETS($(_LE[err]),$(_LT[trend + 1])$(damped ? "d" : ""),$(_LT[season + 1]))"
    EtsFit(Dict{Symbol, Any}(:method => method,
        :components => (_LE[err], _LT[trend + 1], _LT[season + 1], damped),
        :error => err, :trend => trend, :season => season, :damped => damped,
        :m => freq, :par => par, :alpha => alpha, :beta => beta, :gamma => gamma,
        :phi => phi, :initstate => init, :states => states, :lik => lik,
        :loglik => -0.5 * lik, :aic => aic, :bic => lik + log(ny) * npar,
        :aicc => aic + 2npar * (npar + 1) / (ny - npar - 1),
        :mse => amse[1], :amse => mean(amse),
        :sigma2 => sum(abs2, filter(!isnan, e)) / (ny - np_), :residuals => e,
        :fitted => fits, :nobs => ny, :k => npar))
end

# zzhw(): the Holt-Winters recursions with the starting values l0, b0, s0
function _zzhw(x, alpha, beta, gamma, seasonal, m, expo, l0, b0, s0)
    n = length(x)
    level, trend = zeros(n + 1), zeros(n + 1)
    season, fits = zeros(n + max(m, 1)), zeros(n)
    level[1], trend[1] = l0, b0
    season[1:m] .= s0
    for i in 1:n
        l, b, s = level[i], trend[i], season[i]
        isnan(s) && (s = seasonal == 1 ? 0.0 : 1.0)
        q = expo ? l * b : l + b
        if seasonal == 1
            fits[i] = q + s
            la = sa = x[i] - fits[i]
        else
            fits[i] = q * s
            la = x[i] / s - q
            sa = x[i] / q - s
        end
        isnan(x[i]) && (la = sa = 0.0)
        level[i+1]  = q + alpha * la
        trend[i+1]  = beta * (expo ? level[i+1] / l : level[i+1] - l) + (1 - beta) * b
        season[i+m] = gamma == 0 ? s : s + gamma * sa
    end
    res = x .- fits
    sum(abs2, filter(!isnan, res); init = 0.0), fits, res, level, trend, season
end

# HoltWintersZZ(): simple exponential smoothing (trend 0) or the methods of
# Holt (1 additive, 2 multiplicative trend) and Holt-Winters (season 1 or 2),
# with simple starting values and the smoothing parameters that minimize the sum
# of squared errors. ets() of R uses it for constant and for very short series.
function _holtwinters(x, m, freq, trend, season; alpha = nothing)
    n = length(x)
    (season == 2 && !(minimum(x) > 0)) && throw(PanelAutoError("data must be positive"))
    full = na_interp(x, freq)
    b0   = 0.0
    if season == 0
        m, l0, s0 = 1, full[1], ones(1)
        if trend > 0
            n < 2 && throw(PanelAutoError("not enough observations"; code = 2001))
            b0 = trend == 2 ? full[2] / full[1] : full[2] - full[1]
        end
    else
        n < 2m && throw(PanelAutoError("not enough observations"; code = 2001))
        l0 = mean(full[1:m])
        b0 = (mean(full[m+1:2m]) - l0) / m
        s0 = season == 1 ? full[1:m] .- l0 : full[1:m] ./ l0
    end
    free = [alpha === nothing, trend > 0, season > 0]
    base = [alpha === nothing ? 0.0 : Float64(alpha), 0.0, 0.0]
    function run(p)
        q = copy(base); q[free] = p
        q, _zzhw(x, q..., season, m, trend == 2, l0, b0, s0)
    end
    par = Float64[]
    if any(free)
        a     = alpha === nothing ? 0.2 / m : alpha
        start = [a, 0.1a, 0.05 * (1 - a)][free]
        par, _, conv = try
            lbfgsb(start, p -> run(p)[2][1], zeros(length(start)), ones(length(start)))
        catch
            throw(PanelAutoError("optimization failure"))
        end
        0 < conv <= 50 && throw(PanelAutoError("optimization failure"))
    end
    (al, be, ga), (sse, fits, res, level, tr, se) = run(par)
    states = reshape(level, :, 1)
    trend > 0 && (states = hcat(states, tr))
    if season > 0
        states = hcat(states, (se[m-i:m-i+n] for i in 0:m-1)...)
    end
    err = season == 2 || trend == 2 ? 2 : 1
    par = [al, be, ga][[true, trend > 0, season > 0]]
    r2  = filter(!isnan, (err == 2 ? res ./ fits : res) .^ 2)
    EtsFit(Dict{Symbol, Any}(
        :method => "ETS($(_LE[err]),$(_LT[trend + 1]),$(_LT[season + 1]))",
        :components => (_LE[err], _LT[trend + 1], _LT[season + 1], false),
        :error => err, :trend => trend, :season => season, :damped => false,
        :m => m, :par => vcat(par, states[1, :]), :alpha => al,
        :beta => trend > 0 ? be : nothing, :gamma => season > 0 ? ga : nothing,
        :phi => nothing, :initstate => states[1, :], :states => states,
        :lik => NaN, :loglik => NaN, :aic => NaN, :bic => NaN, :aicc => NaN,
        :mse => NaN, :amse => NaN, :sse => sse,
        :sigma2 => isempty(r2) ? NaN : mean(r2), :residuals => res,
        :fitted => fits, :nobs => n, :k => length(par) + size(states, 2) + 1,
        :holtwinters => true))
end

# ets(): the methods of Holt-Winters, Holt or simple exponential smoothing for a
# series too short for the likelihood
function _short(y, m, ts, ss)
    trend = ts == 'M' ? 2 : 1
    hw(t, s) = try
        _holtwinters(y, m, m, t, s)
    catch err
        err isa InterruptException && rethrow()
        nothing
    end
    if ss in "AM"
        fit = hw(trend, ss == 'A' ? 1 : 2)
        fit === nothing || return fit
    end
    if ts in "AM"
        fit = hw(trend, 0)
        fit === nothing || return fit
    end
    fit1 = ts == 'N' && ss == 'N' ? nothing : hw(trend, 0)
    fit2 = hw(0, 0)
    fit2 === nothing && throw(PanelAutoError("not enough observations"; code = 2001))
    fit1 !== nothing && fit1[:sigma2] < fit2[:sigma2] ? fit1 : fit2
end

"""
    ets(y; m = 1, model = nothing, damped = nothing, additive_only = false,
        allow_multiplicative_trend = false, restrict = true, ic = "aicc",
        bounds = "both", lower = [1e-4, 1e-4, 1e-4, 0.8],
        upper = [0.9999, 0.9999, 0.9999, 0.98], nmse = 3)

Find the best exponential smoothing state space model ETS(E,T,S) of a time
series by an information criterion, as `ets()` of the R package forecast.
`m` is the seasonal period; `model` three letters of the error (A, M, Z),
trend (N, A, M, Z) and season (N, A, M, Z), Z choosing. By default "ZZZ", but a
constant series gets simple exponential smoothing with alpha = 0.99999, as in R.
Missing values (`NaN`) are filtered over, as in R. A very short series is
estimated by the methods of Holt-Winters, Holt or simple exponential smoothing,
without a likelihood (`:holtwinters` is `true` and the criteria are `NaN`).
Returns an [`EtsFit`](@ref).
"""
function ets(y::AbstractVector; m::Integer = 1,
             model::Union{AbstractString, Nothing} = nothing,
             damped = nothing, additive_only::Bool = false,
             allow_multiplicative_trend::Bool = false, restrict::Bool = true,
             ic::AbstractString = "aicc", bounds::AbstractString = "both",
             lower = [1e-4, 1e-4, 1e-4, 0.8],
             upper = [0.9999, 0.9999, 0.9999, 0.98], nmse::Int = 3)
    y = Float64.(collect(y))
    all(isnan, y) && throw(PanelAutoError("no observations"; code = 2000))
    if model === nothing && is_constant(y)
        fit = _holtwinters(y, 1, max(1, Int(m)), 0, 0; alpha = 0.99999)
        fit[:method] = "Simple exponential smoothing"
        fit[:models] = Dict{Symbol, Any}[]; fit[:ic] = ic; fit[:x] = y
        return fit
    end
    model = model === nothing ? "ZZZ" : uppercase(model)
    (length(model) == 3 && model[1] in "AMZ" && model[2] in "NAMZ" &&
     model[3] in "NAMZ") ||
        throw(PanelAutoError("model must be three letters: error A, M or Z; " *
                             "trend N, A, M or Z; season N, A, M or Z"))
    ic in ("aicc", "aic", "bic") ||
        throw(PanelAutoError("ic must be \"aicc\", \"aic\" or \"bic\""))
    bounds in ("both", "usual", "admissible") ||
        throw(PanelAutoError("bounds must be \"both\", \"usual\" or \"admissible\""))
    1 <= nmse <= 30 || throw(PanelAutoError("nmse must be between 1 and 30"))
    lower, upper = Float64.(collect(lower)), Float64.(collect(upper))
    any(upper .< lower) &&
        throw(PanelAutoError("lower limits must be less than upper limits"))
    n = length(y)
    m = max(1, Int(m))
    es, ts, ss = model[1], model[2], model[3]
    n <= m && (ss = 'N')
    if m == 1
        ss in "AM" && throw(PanelAutoError("Nonseasonal data"))
        ss = 'N'
    end
    if m > 24
        ss in "AM" && throw(PanelAutoError("Frequency too high"))
        ss = 'N'
    end
    if restrict
        ((es == 'A' && (ts == 'M' || ss == 'M')) ||
         (es == 'M' && ts == 'M' && ss == 'A') ||
         (additive_only && (es == 'M' || ts == 'M' || ss == 'M'))) &&
            throw(PanelAutoError("Forbidden model combination"))
    end
    pos = minimum(filter(!isnan, y)) > 0
    (!pos && es == 'M') &&
        throw(PanelAutoError("Inappropriate model for data with negative or zero values"))
    (damped === true && ts == 'N') &&
        throw(PanelAutoError("Forbidden model combination"))
    npars = 2 + 2 * (ts in "AM") + m * (ss in "AM") +
            (damped === nothing ? 0 : Int(damped))
    if count(!isnan, y) <= npars + 4
        fit = _short(y, m, ts, ss)
        fit[:models] = Dict{Symbol, Any}[]; fit[:ic] = ic; fit[:x] = y
        return fit
    end
    E = es == 'Z' ? (1, 2) : es == 'A' ? (1,) : (2,)
    T = ts == 'Z' ? (allow_multiplicative_trend ? (0, 1, 2) : (0, 1)) :
        ts == 'N' ? (0,) : ts == 'A' ? (1,) : (2,)
    S = ss == 'Z' ? (0, 1, 2) : ss == 'N' ? (0,) : ss == 'A' ? (1,) : (2,)
    Dm = damped === nothing ? (true, false) : (Bool(damped),)
    best, best_ic = nothing, Inf
    models = Dict{Symbol, Any}[]
    for e_ in E, t_ in T, s_ in S, d_ in Dm
        (t_ == 0 && d_) && continue
        if restrict
            (e_ == 1 && (t_ == 2 || s_ == 2)) && continue
            (e_ == 2 && t_ == 2 && s_ == 1) && continue
            (additive_only && (e_ == 2 || t_ == 2 || s_ == 2)) && continue
        end
        (!pos && e_ == 2) && continue
        fit = _model(y, e_, t_, s_, d_, lower, upper, bounds, m, nmse)
        fit === nothing && continue
        push!(models, Dict{Symbol, Any}(:method => fit[:method], :error => e_,
            :trend => t_, :damped => Int(d_), :season => s_,
            :alpha => fit[:alpha], :beta => fit[:beta], :gamma => fit[:gamma],
            :phi => fit[:phi], :loglik => fit[:loglik], :aic => fit[:aic],
            :aicc => fit[:aicc], :bic => fit[:bic], :sigma2 => fit[:sigma2],
            :k => fit[:k]))
        val = fit[Symbol(ic)]
        (!isnan(val) && val < best_ic) && ((best, best_ic) = (fit, val))
    end
    best === nothing && throw(PanelAutoError("No model able to be fitted"))
    best[:models] = models
    best[:ic] = ic
    best[:x] = y
    best
end

# ------------------------------------------------------------------------------
# forecasts: class1(), class2(), class3() of forecast
# ------------------------------------------------------------------------------
function _class1(h, last, trend, season, damped, m, sigma2, alpha, beta,
                 gamma, phi)
    p  = length(last)
    Hm = zeros(p); Hm[1] = 1.0
    season == 1 && (Hm[p] = 1.0)
    trend == 1 && (Hm[2] = damped ? phi : 1.0)
    F = zeros(p, p); F[1, 1] = 1.0
    trend == 1 && (F[1, 2] = F[2, 2] = damped ? phi : 1.0)
    if season == 1
        F[p - m + 1, p] = 1.0
        m > 1 && (F[p-m+2:p, p-m+1:p-1] = Matrix{Float64}(I, m - 1, m - 1))
    end
    G = zeros(p); G[1] = alpha
    trend == 1 && (G[2] = beta)
    season == 1 && (G[p - m + 1] = gamma)       # the first seasonal state
    mu = zeros(h); cj = zeros(max(h - 1, 1))
    Fj = Matrix{Float64}(I, p, p)
    for i in 1:h-1
        mu[i] = dot(Hm, Fj * last)
        cj[i] = dot(Hm, Fj * G)
        Fj    = Fj * F
    end
    mu[h] = dot(Hm, Fj * last)
    vr = h > 1 ? vcat(sigma2, sigma2 .* (1 .+ cumsum(cj[1:h-1] .^ 2))) : [sigma2]
    mu, vr, vcat(cj, 0.0)[1:h]
end

function _class2(h, last, trend, season, damped, m, sigma2, alpha, beta,
                 gamma, phi)
    mu, _, cj = _class1(h, last, trend, season, damped, m, sigma2, alpha,
                        beta, gamma, phi)
    theta = zeros(h); theta[1] = mu[1]^2
    for j in 2:h
        theta[j] = mu[j]^2 + sigma2 * sum(cj[k]^2 * theta[j - k] for k in 1:j-1)
    end
    mu, (1 + sigma2) .* theta .- mu .^ 2
end

function _class3(h, last, trend, damped, m, sigma2, alpha, beta, gamma, phi)
    p  = length(last)
    H2 = reshape(vcat(zeros(m - 1), 1.0), 1, :)
    if trend == 0
        H1 = fill(1.0, 1, 1); F1 = fill(1.0, 1, 1); G1 = fill(alpha, 1, 1)
    else
        ph = damped ? phi : 1.0
        H1 = [1.0 ph]; F1 = [1.0 ph; 0.0 ph]; G1 = [alpha, beta] * H1
    end
    F2 = zeros(m, m); F2[1, m] = 1.0
    F2[2:m, 1:m-1] = Matrix{Float64}(I, m - 1, m - 1)
    G2 = zeros(m, m); G2[1, m] = gamma
    Mh  = last[1:p-m] * last[p-m+1:p]'
    Vh  = zeros(length(Mh), length(Mh))
    H21 = kron(H2, H1); F21 = kron(F2, F1); G21 = kron(G2, G1)
    K   = kron(G2, F1) + kron(F2, G1)
    mu, vr = zeros(h), zeros(h)
    for i in 1:h
        mu[i] = (H1 * Mh * H2')[1]
        vr[i] = (1 + sigma2) * (H21 * Vh * H21')[1] + sigma2 * mu[i]^2
        vM = vec(Mh)
        Vh = F21 * Vh * F21' + sigma2 * (F21 * Vh * G21' + G21 * Vh * F21' +
             K * (Vh + vM * vM') * K' + sigma2 * G21 * (3Vh + 2vM * vM') * G21')
        Mh = F1 * Mh * F2' + G1 * Mh * G2' * sigma2
    end
    mu, vr
end

"""
    forecast_ets(fit, h = 10; level = [80, 95])

forecast.ets(): point forecasts and analytical prediction intervals of the
model classes 1-3 (Hyndman et al., 2008); a multiplicative trend and an
additive error with a multiplicative season have point forecasts only. Returns
`(mean, var, lower, upper, level)`.
"""
function forecast_ets(fit::EtsFit, h::Int = 10; level = [80, 95])
    last = fit[:states][end, :]
    trend, season, err, damped = fit[:trend], fit[:season], fit[:error],
                                 fit[:damped]
    m     = season > 0 ? fit[:m] : 1
    phi   = damped ? fit[:phi] : 1.0
    beta  = fit[:beta] === nothing ? 0.0 : fit[:beta]
    gamma = fit[:gamma] === nothing ? 0.0 : fit[:gamma]
    if trend == 2 || (err == 1 && season == 2)
        s = season > 0 ? last[2+(trend > 0):end] : Float64[]
        mean_ = _fcast(last[1], trend > 0 ? last[2] : 0.0, s, m, trend, season, phi, h)
        var   = fill(NaN, h)
    elseif err == 1
        mean_, var, _ = _class1(h, last, trend, season, damped, m, fit[:sigma2],
                                fit[:alpha], beta, gamma, phi)
    elseif season != 2
        mean_, var = _class2(h, last, trend, season, damped, m, fit[:sigma2],
                             fit[:alpha], beta, gamma, phi)
    else
        mean_, var = _class3(h, last, trend, damped, m, fit[:sigma2],
                             fit[:alpha], beta, gamma, phi)
    end
    lv = Float64.(collect(level))
    z  = _qnorm.(0.5 .+ lv ./ 200)
    # a variance of 0 can be slightly negative by rounding (NaN is kept)
    var = max.(var, 0.0)
    sd = sqrt.(var)
    (mean = mean_, var = var, lower = mean_ .- sd * z', upper = mean_ .+ sd * z',
     level = lv)
end
