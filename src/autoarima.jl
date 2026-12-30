################################################################################
# auto.arima() of the R package forecast (9.1.0, R/newarima2.R and R/arima.R):
# the Hyndman-Khandakar (2008) algorithm with its default arguments
################################################################################

_ic_of(fit::ArimaFit, ic::AbstractString) =
    ic == "bic" ? fit[:bic] : ic == "aic" ? fit[:aic] : fit[:aicc]

# R's cat(): 7 significant digits, Inf for a rejected model
_fmt(v::Real) = v == Inf ? "Inf" : string(round(v; sigdigits = 7))

function _label(order, seasonal, m, use_season, constant)
    s = "ARIMA($(order[1]),$(order[2]),$(order[3]))"
    use_season && (s *= "($(seasonal[1]),$(seasonal[2]),$(seasonal[3]))[$m]")
    d = order[2] + seasonal[2]
    s * (constant && d == 0 ? " with non-zero mean" :
         constant && d == 1 ? " with drift        " :
         !constant && d == 0 ? " with zero mean    " : "                   ")
end

"""
    myarima(x, order, seasonal, m; constant = true, ic = "aic", trace = false,
            approximation = false, offset = 0.0, xreg = nothing,
            xreg_names = nothing, method = nothing)

forecast's myarima(): one model with a drift (d + D = 1) or a mean (d + D =
0), its information criteria and the checks of its roots and coefficient
variances; `:ic` is `Inf` for a failed or rejected model.
"""
function myarima(x::AbstractVector, order, seasonal, m::Int;
                 constant::Bool = true, ic::AbstractString = "aic",
                 trace::Bool = false, approximation::Bool = false,
                 offset::Real = 0.0, xreg = nothing, xreg_names = nothing,
                 method = nothing)
    miss  = isnan.(x)
    nz    = findall(!, miss)
    n     = count(!, miss[nz[1]:nz[end]])
    use_season = sum(seasonal) > 0 && m > 0
    diffs = order[2] + seasonal[2]
    method === nothing && (method = approximation ? "CSS" : "CSS-ML")
    xr, names = xreg, xreg_names
    include_mean = constant
    if diffs == 1 && constant
        drift = reshape(collect(1.0:length(x)), :, 1)
        xr    = xreg === nothing ? drift : hcat(drift, xreg)
        names = vcat("drift", xreg_names !== nothing ? collect(xreg_names) :
                     xreg === nothing ? String[] :
                     ["xreg$i" for i in 1:size(xreg, 2)])
        include_mean = true
    end
    fit = try
        # suppressWarnings() as in R
        Logging.with_logger(Logging.NullLogger()) do
            arima(x; order = order, seasonal = use_season ? seasonal : (0, 0, 0),
                  period = use_season ? m : 1, xreg = xr,
                  include_mean = include_mean, method = method,
                  xreg_names = names)
        end
    catch
        trace && println(" ", _label(order, seasonal, m, use_season, constant),
                         " : Inf")
        return ArimaFit(Dict{Symbol, Any}(:ic => Inf))
    end
    nstar = n - order[2] - seasonal[2] * m
    npar  = count(fit[:mask]) + 1
    method == "CSS" && (fit[:aic] = offset + nstar * log(fit[:sigma2]) + 2npar)
    if !isnan(fit[:aic])
        fit[:bic]  = fit[:aic] + npar * (log(nstar) - 2)
        fit[:aicc] = fit[:aic] + 2npar * (npar + 1) / (nstar - npar - 1)
        fit[:ic]   = _ic_of(fit, ic)
    else
        fit[:aic] = fit[:bic] = fit[:aicc] = fit[:ic] = Inf
    end
    # unbiased residual variance
    fit[:sigma2] = sum(abs2, filter(!isnan, fit[:residuals])) /
                   (nstar - npar + 1)
    minroot = 2.0
    if order[1] + seasonal[1] > 0
        tv = fit[:model].phi
        k  = findlast(v -> abs(v) > 1e-8, tv)
        k === nothing ||
            (minroot = min(minroot, minimum(abs.(_polyroot(vcat(1.0,
                                                    -tv[1:k]))))))
    end
    if order[3] + seasonal[3] > 0 && fit[:ic] < Inf
        tv = fit[:model].theta
        k  = findlast(v -> abs(v) > 1e-8, tv)
        k === nothing ||
            (minroot = min(minroot, minimum(abs.(_polyroot(vcat(1.0,
                                                    tv[1:k]))))))
    end
    # checkarima(): a NaN standard error
    vc  = fit[:var_coef]
    bad = !isempty(vc) && any(v -> v < 0 || isnan(v), diag(vc))
    (minroot < 1 + 1e-2 || bad) && (fit[:ic] = Inf)
    fit[:xreg] = xr
    fit[:xreg_names] = names
    fit[:constant] = constant
    trace && println(" ", arima_string(fit; padding = true), " : ",
                     _fmt(fit[:ic]))
    fit
end

_newmodel(p, d, q, P, D, Q, constant, results) =
    !any(r -> (r[1], r[2], r[3], r[4], r[5], r[6], r[7]) ==
              (p, d, q, P, D, Q, Bool(constant)), results)

function search_arima(x, d, D, m, max_p, max_q, max_P, max_Q, max_order, ic,
                      trace, approximation, xreg, xreg_names, offset,
                      allowdrift, allowmean, method)
    allowdrift = allowdrift && (d + D) == 1
    allowmean  = allowmean && (d + D) == 0
    maxK       = Int(allowdrift || allowmean)
    best_ic, bestfit, constant = Inf, nothing, false
    for p in 0:max_p, q in 0:max_q, P in 0:max_P, Q in 0:max_Q, K in 0:maxK
        p + q + P + Q > max_order && continue
        fit = myarima(x, (p, d, q), (P, D, Q), m; constant = K == 1, ic = ic,
                      trace = trace, approximation = approximation,
                      offset = offset, xreg = xreg, xreg_names = xreg_names,
                      method = method)
        if fit[:ic] < best_ic
            best_ic, bestfit, constant = fit[:ic], fit, K == 1
        end
    end
    bestfit === nothing &&
        throw(PanelAutoError("No ARIMA model able to be estimated"))
    if approximation
        trace && println("\n Now re-fitting the best model(s) without approximations...")
        a = bestfit[:arma]
        newbest = myarima(x, (a[1], a[6], a[2]), (a[3], a[7], a[4]), m;
                          constant = constant, ic = ic, xreg = xreg,
                          xreg_names = xreg_names, method = method)
        if newbest[:ic] == Inf
            bestfit = search_arima(x, d, D, m, max_p, max_q, max_P, max_Q,
                                   max_order, ic, trace, false, xreg,
                                   xreg_names, offset, allowdrift, allowmean,
                                   method)
            bestfit[:ic] = _ic_of(bestfit, ic)
        else
            bestfit = newbest
        end
    end
    bestfit
end

"""
    auto_arima(y; m = 1, d = nothing, D = nothing, max_p = 5, max_q = 5,
               max_P = 2, max_Q = 2, max_order = 5, max_d = 2, max_D = 1,
               start_p = 2, start_q = 2, start_P = 1, start_Q = 1,
               stationary = false, seasonal = true, ic = "aicc",
               stepwise = true, nmodels = 94, trace = false,
               approximation = nothing, method = nothing, truncate = nothing,
               xreg = nothing, xreg_names = nothing, allowdrift = true,
               allowmean = true)

Find the best ARIMA model of a time series, as `auto.arima()` of the R
package forecast (Hyndman and Khandakar, 2008) with its default tests:
`nsdiffs(test = "seas")` for D and `ndiffs(test = "kpss")` for d. `m` is the
seasonal period (R's `frequency()`); `approximation` defaults to `n > 150 ||
m > 12`. Returns the best [`ArimaFit`](@ref) with `:aic`, `:aicc`, `:bic`,
`:x`, `:xreg` and `:fitted`.
"""
function auto_arima(y::AbstractVector; m::Integer = 1, d = nothing,
                    D = nothing, max_p::Int = 5, max_q::Int = 5,
                    max_P::Int = 2, max_Q::Int = 2, max_order::Int = 5,
                    max_d::Int = 2, max_D::Int = 1, start_p::Int = 2,
                    start_q::Int = 2, start_P::Int = 1, start_Q::Int = 1,
                    stationary::Bool = false, seasonal::Bool = true,
                    ic::AbstractString = "aicc", stepwise::Bool = true,
                    nmodels::Int = 94, trace::Bool = false,
                    approximation = nothing, method = nothing,
                    truncate = nothing, xreg = nothing, xreg_names = nothing,
                    allowdrift::Bool = true, allowmean::Bool = true)
    ic in ("aicc", "aic", "bic") ||
        throw(PanelAutoError("ic must be \"aicc\", \"aic\" or \"bic\""))
    x      = Float64.(collect(y))
    miss   = isnan.(x)
    all(miss) && throw(PanelAutoError("All data are missing"))
    first  = findfirst(!, miss); last = findlast(!, miss)
    serieslength = count(!, miss[first:last])
    if xreg !== nothing
        xreg = reshape(Float64.(collect(xreg)), length(x), :)[first:end, :]
        xreg_names === nothing && (xreg_names = size(xreg, 2) == 1 ? ["xreg"] :
                                   ["xreg$i" for i in 1:size(xreg, 2)])
    end
    x      = x[first:end]
    orig_x = copy(x)                   # without the leading missing values
    approximation === nothing && (approximation = length(x) > 150 || m > 12)
    freq = m < 1 ? 1 : round(Int, m)              # R's frequency(x)
    if is_constant(x)
        fit = allowmean ? arima(x; fixed = [mean(filter(!isnan, x))]) :
                          arima(x; include_mean = false)
        _arima_criteria!(fit)
        fit[:x] = orig_x; fit[:constant] = true; fit[:xreg] = nothing
        fit[:m] = 1; fit[:ic_name] = ic
        # forecast.Arima() repeats the first value of such a series
        fit[:constant_series] = true
        _finish!(fit, x, freq)
        return fit
    end
    m = !seasonal ? 1 : m < 1 ? 1 : round(Int, m)
    max_p = min(max_p, serieslength ÷ 3)
    max_q = min(max_q, serieslength ÷ 3)
    max_P = min(max_P, floor(Int, serieslength / 3 / m))
    max_Q = min(max_Q, floor(Int, serieslength / 3 / m))
    serieslength <= 3 && (ic = "aic")
    xregg = nothing
    xx    = copy(x)
    if xreg !== nothing
        cols = [j for j in 1:size(xreg, 2) if !is_constant(xreg[:, j])]
        if !isempty(cols)
            xregg = xreg[:, cols]
            Xc    = hcat(ones(length(x)), xregg)
            ok    = vec(.!any(isnan.(Xc); dims = 2))
            sv    = svdvals(Xc[ok, :])
            minimum(sv) / sum(sv) < eps(Float64) &&
                throw(PanelAutoError("xreg is rank deficient"))
            j = .!isnan.(x) .& vec(.!any(isnan.(xregg); dims = 2))
            coef, _, _ = _lm(x[j], Xc[j, :])
            xx[j] = x[j] .- Xc[j, :] * replace(coef, NaN => 0.0)
        end
    end
    stationary && (d = D = 0)
    if m == 1
        D = 0; max_P = max_Q = 0
    elseif D === nothing && length(xx) <= 2m
        D = 0
    elseif D === nothing
        D = nsdiffs(xx, m; max_D = max_D)
        if D > 0 && xregg !== nothing
            dxr = _diff(xregg, m, D)
            any(is_constant(dxr[:, j]) for j in 1:size(dxr, 2)) && (D -= 1)
        end
        (D > 0 && all(isnan, _diff(xx, m, D))) && (D -= 1)
    end
    dx = D > 0 ? _diff(xx, m, D) : xx
    diffxreg = xregg === nothing ? nothing : (D > 0 ? _diff(xregg, m, D) : xregg)
    if d === nothing
        d = ndiffs(dx; max_d = max_d)
        if d > 0 && diffxreg !== nothing
            dxr = _diff(diffxreg, 1, d)
            any(is_constant(dxr[:, j]) for j in 1:size(dxr, 2)) && (d -= 1)
        end
        (d > 0 && all(isnan, _diff(dx, 1, d))) && (d -= 1)
    end
    d > 0 && (dx = _diff(dx, 1, d))
    isempty(dx) && throw(PanelAutoError("Not enough data to proceed"))
    meth = method === nothing ? "CSS-ML" : method
    if is_constant(dx)
        drift = reshape(collect(1.0:length(x)), :, 1)
        fit = if xreg === nothing
            if D > 0 && d == 0
                arima(x; order = (0, d, 0), seasonal = (0, D, 0), period = m,
                      xreg = drift, fixed = [mean(filter(!isnan, dx ./ m))],
                      xreg_names = ["drift"], method = meth)
            elseif D > 0 && d > 0
                arima(x; order = (0, d, 0), seasonal = (0, D, 0), period = m,
                      method = meth)
            elseif d == 2
                arima(x; order = (0, d, 0), method = meth)
            elseif d < 2
                arima(x; order = (0, d, 0), xreg = d == 1 ? drift : nothing,
                      fixed = [mean(filter(!isnan, dx))],
                      xreg_names = d == 1 ? ["drift"] : nothing, method = meth)
            else
                throw(PanelAutoError("Data follow a simple polynomial and " *
                                     "are not suitable for ARIMA modeling."))
            end
        else
            arima(x; order = (0, d, 0), seasonal = D > 0 ? (0, D, 0) : (0, 0, 0),
                  period = m, xreg = xreg, xreg_names = xreg_names,
                  method = meth)
        end
        if xreg === nothing && (D > 0 && d == 0 || D == 0 && d == 1)
            fit[:xreg] = reshape(collect(1.0:length(x)), :, 1)
            fit[:xreg_names] = ["drift"]
        elseif xreg !== nothing
            fit[:xreg] = xreg; fit[:xreg_names] = xreg_names
        end
        _arima_criteria!(fit)
        fit[:x] = orig_x; fit[:m] = m; fit[:ic_name] = ic
        _finish!(fit, x, freq)
        return fit
    end
    if m > 1
        max_P > 0 && (max_p = min(max_p, m - 1))
        max_Q > 0 && (max_q = min(max_q, m - 1))
    end
    # constant offset of the AIC of CSS fits (white noise model)
    offset = 0.0
    if approximation
        # as R: all models are then fitted to the truncated series
        if truncate !== nothing && length(x) > truncate
            x = x[end-truncate+1:end]
            xreg === nothing || (xreg = xreg[end-truncate+1:end, :])
        end
        try
            f0 = arima(x; order = (0, d, 0),
                       seasonal = D > 0 ? (0, D, 0) : (0, 0, 0),
                       period = D > 0 ? m : 1,
                       xreg = xreg, xreg_names = xreg_names)
            offset = -2 * f0[:loglik] - serieslength * log(f0[:sigma2])
        catch
            offset = 0.0
        end
    end
    allowdrift = allowdrift && (d + D) == 1
    allowmean  = allowmean && (d + D) == 0
    constant   = allowdrift || allowmean
    (approximation && trace) &&
        println("\n Fitting models using approximations to speed things up...")
    if !stepwise
        bestfit = search_arima(x, d, D, m, max_p, max_q, max_P, max_Q,
                               max_order, ic, trace, approximation, xreg,
                               xreg_names, offset, allowdrift, allowmean,
                               method)
        bestfit[:x] = orig_x; bestfit[:m] = m; bestfit[:ic_name] = ic
        _finish!(bestfit, x, freq)
        trace && println("\n Best model: ", arima_string(bestfit; padding = true), "\n")
        return bestfit
    end
    if length(x) < 10
        start_p, start_q = min(start_p, 1), min(start_q, 1)
        start_P = start_Q = 0
    end
    p = start_p = min(start_p, max_p)
    q = start_q = min(start_q, max_q)
    P = start_P = min(start_P, max_P)
    Q = start_Q = min(start_Q, max_Q)
    results = Tuple{Int, Int, Int, Int, Int, Int, Bool, Float64}[]
    fitm(pp, qq, PP, QQ, cc) = myarima(x, (pp, d, qq), (PP, D, QQ), m;
        constant = cc, ic = ic, trace = trace, approximation = approximation,
        offset = offset, xreg = xreg, xreg_names = xreg_names, method = method)
    bestfit = fitm(p, q, P, Q, constant)
    push!(results, (p, d, q, P, D, Q, constant, bestfit[:ic]))
    fit = fitm(0, 0, 0, 0, constant)
    push!(results, (0, d, 0, 0, D, 0, constant, fit[:ic]))
    if fit[:ic] < bestfit[:ic]
        bestfit = fit; p = q = P = Q = 0
    end
    k = 2
    if max_p > 0 || max_P > 0
        pp, PP = Int(max_p > 0), Int(m > 1 && max_P > 0)
        fit = fitm(pp, 0, PP, 0, constant)
        push!(results, (pp, d, 0, PP, D, 0, constant, fit[:ic]))
        if fit[:ic] < bestfit[:ic]
            bestfit = fit
            p, P, q, Q = pp, PP, 0, 0
        end
        k += 1
    end
    if max_q > 0 || max_Q > 0
        qq, QQ = Int(max_q > 0), Int(m > 1 && max_Q > 0)
        fit = fitm(0, qq, 0, QQ, constant)
        push!(results, (0, d, qq, 0, D, QQ, constant, fit[:ic]))
        if fit[:ic] < bestfit[:ic]
            bestfit = fit
            p, P, Q, q = 0, 0, QQ, qq
        end
        k += 1
    end
    if constant
        fit = fitm(0, 0, 0, 0, false)
        push!(results, (0, d, 0, 0, D, 0, false, fit[:ic]))
        # as R since forecast 9.1.0: the search goes on without a constant
        if fit[:ic] < bestfit[:ic]
            bestfit = fit
            p = q = P = Q = 0
            constant = false
        end
        k += 1
    end
    # the neighbors in the order of auto.arima(): (dp, dq, dP, dQ)
    moves = ((0, 0, -1, 0), (0, 0, 0, -1), (0, 0, 1, 0), (0, 0, 0, 1),
             (0, 0, -1, -1), (0, 0, -1, 1), (0, 0, 1, -1), (0, 0, 1, 1),
             (-1, 0, 0, 0), (0, -1, 0, 0), (1, 0, 0, 0), (0, 1, 0, 0),
             (-1, -1, 0, 0), (-1, 1, 0, 0), (1, -1, 0, 0), (1, 1, 0, 0))
    startk = 0
    while startk < k && k < nmodels
        startk   = k
        improved = false
        for (dp, dq, dP, dQ) in moves
            pp, qq, PP, QQ = p + dp, q + dq, P + dP, Q + dQ
            (pp < 0 || qq < 0 || PP < 0 || QQ < 0 || pp > max_p ||
             qq > max_q || PP > max_P || QQ > max_Q) && continue
            _newmodel(pp, d, qq, PP, D, QQ, constant, results) || continue
            k += 1
            if k > nmodels
                improved = true                       # R's `next`
                break
            end
            fit = fitm(pp, qq, PP, QQ, constant)
            push!(results, (pp, d, qq, PP, D, QQ, constant, fit[:ic]))
            if fit[:ic] < bestfit[:ic]
                bestfit = fit
                p, q, P, Q = pp, qq, PP, QQ
                improved = true
                break
            end
        end
        improved && continue
        if (allowdrift || allowmean) &&
           _newmodel(p, d, q, P, D, Q, !constant, results)
            k += 1
            k > nmodels && continue
            fit = fitm(p, q, P, Q, !constant)
            push!(results, (p, d, q, P, D, Q, !constant, fit[:ic]))
            if fit[:ic] < bestfit[:ic]
                bestfit = fit
                constant = !constant
            end
        end
    end
    k > nmodels && @warn "Stepwise search was stopped early due to reaching " *
                         "the model number limit: `nmodels = $nmodels`"
    # refit by ML if the criteria were approximated
    if approximation && haskey(bestfit, :arma)
        trace && println("\n Now re-fitting the best model(s) without approximations...")
        for i in sortperm([r[8] for r in results]; alg = MergeSort)
            r   = results[i]
            fit = myarima(x, (r[1], d, r[3]), (r[4], D, r[6]), m;
                          constant = r[7], ic = ic, trace = trace,
                          xreg = xreg, xreg_names = xreg_names, method = method)
            if fit[:ic] < Inf
                bestfit = fit
                break
            end
        end
    end
    (bestfit[:ic] == Inf && method != "CSS") &&
        throw(PanelAutoError("No suitable ARIMA model found"))
    bestfit[:x] = orig_x; bestfit[:m] = m; bestfit[:ic_name] = ic
    _finish!(bestfit, x, freq)
    trace && println("\n Best model: ", arima_string(bestfit; padding = true), "\n")
    bestfit
end

# fitted values: x - residuals (fitted.Arima() with h = 1)
# the AICc and BIC of forecast::Arima(), which auto.arima() returns for a
# constant series or differences
function _arima_criteria!(fit::ArimaFit)
    res   = Float64.(fit[:residuals])
    ok    = findall(!isnan, res)
    n     = isempty(ok) ? 0 : count(!isnan, res[first(ok):last(ok)])
    arma  = fit[:arma]
    nstar = n - arma[6] - arma[7] * arma[5]
    npar  = count(fit[:mask]) + 1
    fit[:aicc] = fit[:aic] + 2npar * (nstar / (nstar - npar - 1) - 1)
    fit[:bic]  = fit[:aic] + npar * ((nstar > 0 ? log(nstar) :
                                      nstar == 0 ? -Inf : NaN) - 2)
    # Arima() adjusts the residual variance to be unbiased
    fit[:sigma2] = sum(abs2, filter(!isnan, res)) / (nstar - npar + 1)
    fit
end

function _finish!(fit::ArimaFit, x::AbstractVector, freq::Int = 1)
    res = fit[:residuals]
    fit[:fitted] = length(res) == length(x) ? x .- res : nothing
    delete!(fit.d, :ic)
    # stats::arima() takes the period of a non-seasonal model from the
    # frequency of the series, as R's auto.arima() reports it
    a = get(fit.d, :arma, nothing)
    if a !== nothing && a[3] == a[4] == a[7] == 0
        a = collect(a); a[5] = freq; fit[:arma] = a
    end
    fit
end

_qnorm(p) = sqrt(2) * erfinv(2p - 1)

"""
    forecast_arima(fit, h = 10; level = [80, 95], xreg = nothing)

forecast.Arima(): point forecasts and prediction intervals of a fitted ARIMA
model (predict.Arima() with KalmanForecast()). Returns a named tuple
`(mean, se, lower, upper, level)` (`lower`, `upper`: h × length(level)).
"""
function forecast_arima(fit::ArimaFit, h::Int = 10; level = [80, 95],
                        xreg = nothing)
    arma  = fit[:arma]
    coef  = fit[:coef]
    names = fit[:coef_names]
    narma = sum(arma[1:4])
    n     = length(fit[:residuals])
    xm    = zeros(h)
    if length(coef) > narma
        cols = Vector{Vector{Float64}}()
        names[narma + 1] == "intercept" && push!(cols, ones(h))
        "drift" in names && push!(cols, collect(Float64, n+1:n+h))
        if xreg !== nothing
            Xn = reshape(Float64.(collect(xreg)), h, :)
            for j in 1:size(Xn, 2); push!(cols, Xn[:, j]); end
        end
        xm = reduce(hcat, cols) * coef[narma+1:end]
    end
    fc, var = kalman_forecast(h, fit[:model])
    mean_ = fc .+ xm
    se    = sqrt.(var .* fit[:sigma2])
    if get(fit.d, :constant_series, false)
        # forecast.Arima(): the first value of a constant series, without
        # uncertainty
        mean_ = fill(Float64(fit[:x][1]), h)
        se    = zeros(h)
    end
    lv    = Float64.(collect(level))
    z     = _qnorm.(0.5 .+ lv ./ 200)
    (mean = mean_, se = se, lower = mean_ .- se * z', upper = mean_ .+ se * z',
     level = lv)
end
