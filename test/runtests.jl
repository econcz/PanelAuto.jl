using PanelAuto
using DataFrames
using DelimitedFiles
import Dates
using Logging
using Test

# reference results of R 4.5.3 with forecast 9.1.0 (auto.arima(), ets()) and
# rpanelauto 1.1.0 on the R datasets and three firms of the Grunfeld data

const DATA = joinpath(@__DIR__, "data")
series(s) = vec(readdlm(joinpath(DATA, s * ".csv"), ',', Float64;
                        skipstart = 1))
const REF = readdlm(joinpath(DATA, "ref.csv"), ','; skipstart = 1)
quiet(f) = with_logger(f, NullLogger())
grunfeld() = begin
    M, _ = readdlm(joinpath(DATA, "grunfeld3.csv"), ','; header = true)
    DataFrame(company = Int.(M[:, 1]), year = Int.(M[:, 2]),
              invest = Float64.(M[:, 3]))
end

# auto.arima() and ets() of forecast 9.1.0, six steps, 95% intervals
const INC = readdlm(joinpath(DATA, "incomplete.csv"), ',', String;
                    skipstart = 1)
nums(s) = [v == "NA" ? NaN : parse(Float64, v) for v in split(s)]
same(a, b) = isnan(b) ? !isfinite(a) : isapprox(a, b; rtol = 2e-5)

@testset "PanelAuto.jl" begin

@testset "auto_arima as R ($(REF[i, 1]))" for i in 1:size(REF, 1)
    m   = REF[i, 2] >= 1 ? Int(REF[i, 2]) : 1
    fit = auto_arima(series(REF[i, 1]); m = m)
    a   = fit[:arma]
    @test string(a[1], a[6], a[2], a[3], a[7], a[4]) ==
          lpad(string(REF[i, 3]), 6, '0')
    @test fit[:constant] == (REF[i, 4] == "TRUE" || REF[i, 4] == true)
    @test isapprox(fit[:aicc], REF[i, 5]; rtol = 1e-7)
end

@testset "ets as R ($(REF[i, 1]))" for i in 1:size(REF, 1)
    m   = REF[i, 2] >= 1 ? Int(REF[i, 2]) : 1
    fit = ets(series(REF[i, 1]); m = m)
    @test fit[:method] == REF[i, 6]
    @test isapprox(fit[:aicc], REF[i, 7]; rtol = 1e-7)
end

@testset "arima with fixed orders and forecasts" begin
    fit = arima(series("air"); order = (2, 1, 1), seasonal = (0, 1, 0),
                period = 12)
    @test isapprox(fit[:loglik], -504.92394; atol = 1e-4)
    @test isapprox(fit[:coef], [0.5960, 0.2143, -0.9819]; atol = 1e-4)
    fc = forecast_ets(ets(series("air"); m = 12), 3)
    @test isapprox(fc.mean[3], 496.52295252; rtol = 1e-6)
    @test isapprox(fc.upper[3, 2], 551.54920344; rtol = 1e-6)
end

@testset "panel as rpanelauto" begin
    d   = grunfeld()
    fit = panelauto(d, "invest", ["company", "year"])
    tab = as_data_frame(fit)
    @test tab.constant == [true, false, false]
    @test isapprox(tab.loglik, [-117.68239, -116.14031, -91.469776];
                   atol = 1e-5)
    fc = panelauto_forecast(fit, 2)
    @test isapprox(fc.mean, [1548.2316, 1609.7632, 459.3, 459.3, 189.6,
                             189.6]; atol = 1e-3)
    @test fc.time[1:2] == [1955, 1956]
    @test panelauto_heterogeneity(fit).order == ["p", "d", "q", "P", "D", "Q"]
    e = as_data_frame(panelauto(d, "invest", ["company", "year"];
                                estimate = ets))
    @test e.error_type == ["M", "A", "A"]
    @test isapprox(e.aicc, [254.63175, 254.16978, 202.2]; atol = 1e-4)
    back = panelauto_forecast(panelauto(d, "invest", ["company", "year"];
                                        reverse = true), 2)
    @test all(ismissing, back.time)
    @test isapprox(back.mean[1:2], [256.0684, 194.5369]; atol = 1e-3)
end

@testset "monthly dates as R" begin
    air = series("air")
    m = DataFrame(id = repeat([1, 2], inner = 48),
                  month = repeat(collect(Dates.Date(2001, 1, 1):Dates.Month(1):
                                         Dates.Date(2004, 12, 1)), 2),
                  y = vcat(air[1:48], air[49:96]))
    fc = panelauto_forecast(panelauto(m, "y", ["id", "month"];
                                      frequency = 12), 2)
    @test fc.time[1:2] == [Dates.Date(2005, 1, 1), Dates.Date(2005, 2, 1)]
    @test isapprox(fc.mean, [199.7220, 206.0561, 312.0, 305.0]; atol = 1e-3)
end

@testset "on_error and input checks" begin
    d = grunfeld()
    d.invest[d.company .== 2] .= NaN
    res = quiet(() -> panelauto(d, "invest", ["company", "year"];
                                on_error = "warn"))
    @test res.models[2].second[:error] !== nothing
    res = quiet(() -> panelauto(d, "invest", ["company", "year"];
                                on_error = "skip"))
    @test length(res.models) == 2
    @test_throws Exception panelauto(d, "invest", ["company", "year"])
    @test_throws PanelAutoError panelauto(d, "nope", ["company", "year"])
    @test_throws PanelAutoError ets(series("air"); m = 12, model = "XYZ")
    @test_throws PanelAutoError auto_arima(series("air"); m = 12, ic = "hq")
end

@testset "changes of forecast 9.1.0" begin
    # the search goes on without a constant after the null model without one
    f = auto_arima(series("lake"))
    @test arima_string(f) == "ARIMA(2,1,1)"
    @test isapprox(f[:aicc], 213.50605182; rtol = 1e-7)
    @test isapprox(forecast_arima(f, 2).mean, [579.59855374, 579.22705085]; rtol = 1e-6)
    # leading missing values: the drift is aligned with the fitted series
    y = vcat(fill(NaN, 3), [21.5, 23.1, 24.2, 24.9, 27.3, 28.1, 30.6, 31.2, 33.4,
             34.1, 35.9, 38.2, 38.8, 40.9, 42.0, 44.4, 45.1])
    f = auto_arima(y)
    @test isapprox(forecast_arima(f, 3).mean, [47.20084271, 48.22984970, 50.07895719];
                   rtol = 1e-5)
    @test length(f[:x]) == 17
    # a constant series with leading missing values
    f = auto_arima(vcat(fill(NaN, 2), fill(5.0, 20)))
    @test forecast_arima(f, 2).mean == [5.0, 5.0]
    # the intervals of ETS(M,N,A) more than one season ahead
    fc = forecast_ets(ets(series("jj"); m = 4, model = "MNA"), 5)
    @test isapprox(fc.lower[:, 2], [5.83202663, 5.29518864, 5.79508821,
                                    4.16279843, 2.28005411]; rtol = 1e-4)
    # a damped multiplicative trend
    fc = forecast_ets(ets(series("austres"); model = "MMN", damped = true), 4)
    @test isapprox(fc.mean, [17702.72203982, 17743.21165103, 17782.98131653,
                             17822.04207076]; rtol = 1e-6)
end

@testset "ets: short series and point forecasts" begin
    f = ets([17.2, 18.9, 16.4, 19.3, 17.8, 18.1, 17.4])
    @test f[:method] == "ETS(A,N,N)" && isapprox(f[:aicc], 26.53634657; rtol = 1e-7)
    # ets(UKgas, "ANM" and "AAM", damped = FALSE, restrict = FALSE): forecast(PI = FALSE)
    for (model, mean) in (("ANM", [1217.878569, 629.251540, 344.329380, 783.658857, 1217.878569]), ("AAM", [1249.135765, 650.798717, 361.796215, 856.441161, 1342.569539]))
        f = ets(series("ukgas"); m = 4, model = model, damped = false, restrict = false)
        c = forecast_ets(f, 5)
        @test isapprox(c.mean, mean; rtol = 1e-6) && all(isnan, c.lower)
    end
    # the period is reported without a season, too
    @test ets(series("ukgas"); m = 4, model = "MAN")[:m] == 4
end

@testset "truncate fits the last observations" begin
    # auto.arima(lynx, approximation = TRUE, truncate = 60)
    f = auto_arima(series("lynx"); approximation = true, truncate = 60)
    @test arima_string(f) == "ARIMA(2,0,2) with non-zero mean"
    @test isapprox(f[:aicc], 997.28153291; rtol = 1e-6)
    @test length(f[:residuals]) == 60 && length(f[:x]) == 114
end

@testset "edge cases as R (forecast 9.1.0)" begin
    # a negative Kalman gain gives NaN (as C's log), not an infinite score
    f = auto_arima(series("ldeaths"); m = 12, approximation = true)
    @test arima_string(f) == "ARIMA(3,0,0)(2,1,0)[12] with drift"
    # a perfect fit has AICc -Inf and is selected, as in R
    e = ets(collect(1.0:36))
    @test e[:method] == "ETS(A,A,N)" && e[:aicc] == -Inf
    @test forecast_ets(e, 12)[:mean] ≈ 37:48
end


@testset "constant and short series as R (forecast 9.1.0)" begin
    # a constant series, a constant difference and one observation are
    # perfect fits: loglik Inf, AIC, AICc and BIC -Inf, with drift where R
    # has it; NaN makes a series non-constant, as is.constant() in R
    for (x, s, f2) in ((fill(5.0, 10), "ARIMA(0,0,0) with non-zero mean", [5.0, 5.0]),
                       ([5.0], "ARIMA(0,0,0) with non-zero mean", [5.0, 5.0]),
                       (collect(1.0:10), "ARIMA(0,1,0) with drift", [11.0, 12.0]))
        f = auto_arima(x)
        @test arima_string(f) == s && f[:loglik] == Inf
        @test f[:aic] == f[:aicc] == f[:bic] == -Inf
        @test forecast_arima(f, 2)[:mean] ≈ f2
    end
    f = auto_arima([2, 4, NaN, 8, 10, 12, 14.0])
    @test arima_string(f) == "ARIMA(0,1,0)"
    @test [f[:loglik], f[:aicc], f[:bic]] ≈ [-11.36280605, 26.05894544, 24.33505001] atol = 1e-6
    f = auto_arima([209.9, 355.3])
    @test [f[:loglik], f[:aicc], f[:bic]] ≈ [-11.41056, 14.82112, 24.20741] atol = 1e-5
    f = auto_arima([209.9, 355.3, 469.9])
    @test f[:aicc] == Inf && isapprox(f[:loglik], -18.25822; atol = 1e-5)
end


NS = [10.2, 9.8, 10.5, 9.9, 10.1, 9.7, 10.4, 10.0, 9.6, 10.3, 9.9, 10.2,
      9.8, 10.1, 10.4, 9.7, 10.0, 10.3, 9.9, 10.1]
SE = [160.1, 129.7, 84.8, 120.1, 160.1, 124.9, 84.8, 116.9, 169.7, 140.9,
      89.7, 123.3, 187.5, 144.1, 92.9, 120.1, 176.1, 147.3, 94.4, 132.9]

@testset "missing values in the seasonal tests as R" begin
    # na.interp() and the robust STL of R (forecast 9.1.0)
    x = copy(SE); x[[1, 20]] .= NaN
    @test isapprox(PanelAuto.na_interp(x, 4)[[1, 20]],
                   [160.817981583907, 124.820463831156]; atol = 1e-9)
    s, t, w = PanelAuto._stl(copy(SE), 4; robust = true)
    @test isapprox(s[1:4], [40.5435717168755, 10.1974598172874,
                            -41.1535843306477, -9.57311534966658]; atol = 1e-9)
    @test isapprox(w[1:7], [0.999852927250893, 0.999722885547083, 0, 0, 1, 0,
                            0.789925732673086]; atol = 1e-9)
    ns7 = copy(NS); ns7[7] = NaN
    se7 = copy(SE); se7[7] = NaN
    @test abs(seasonal_strength(ns7, 4) - 0.182926605868313) < 1e-10
    @test abs(seasonal_strength(se7, 4) - 0.989058896205654) < 1e-10
    @test nsdiffs(ns7, 4) == 0 && nsdiffs(se7, 4) == 1
    f = auto_arima(ns7; m = 4)
    @test arima_string(f) == "ARIMA(1,0,0) with non-zero mean"
    @test abs(f[:aicc] - 1.6305270598387) < 1e-8
    f = auto_arima(se7; m = 4)
    @test collect(f[:arma]) == [0, 0, 1, 0, 4, 0, 1]
    @test abs(f[:aicc] - 108.216904478677) < 1e-8
end

@testset "bulk search keeps the period as R" begin
    for m in (4, 12)
        f = auto_arima(NS; m = m, stepwise = false)
        @test collect(f[:arma]) == [2, 0, 0, 0, m, 0, 0]
        @test isapprox(f[:aicc], -0.4281819952; atol = 1e-8)
    end
end

@testset "constant series: forecasts and period as R" begin
    for allowmean in (false, true)
        fc = forecast_arima(auto_arima(fill(5.0, 10); allowmean = allowmean), 2)
        @test all(fc.mean .== 5) && all(fc.lower .== 5) && all(fc.upper .== 5)
    end
    f  = auto_arima(repeat([10, 20, 15, 25.0], 6); m = 4)
    fc = forecast_arima(f, 2)
    @test abs(f[:sigma2] - 6.74999325000675e-05) < 1e-15
    @test isapprox(fc.lower[:, 2], [9.98389726075791, 19.9838972607579];
                   atol = 1e-8)
    f  = auto_arima(collect(1:12.0) .^ 2)
    @test abs(f[:sigma2] - 4.00000289994008) < 1e-10
    f  = auto_arima(NS; m = 4)
    @test collect(f[:arma]) == [2, 0, 0, 0, 4, 0, 0]
    @test abs(f[:aicc] + 0.428181995154707) < 1e-8
end


@testset "seasonal test guards as R" begin
    x = [160.1, 129.7, 84.8, 120.1, 160.1, 124.9, 84.8, 116.9]
    @test_throws ArgumentError seasonal_strength(x, 4)
    @test (@test_logs (:warn,) nsdiffs(x, 4)) == 0
    @test nsdiffs(vcat(x, 169.7), 4) == 1
    y = vcat([NaN, 5.0], fill(NaN, 8))
    @test_throws ArgumentError na_interp(y, 4)
    @test (@test_logs (:warn,) nsdiffs(y, 4)) == 0
    z = zeros(16); z[7] = NaN
    @test isnan(seasonal_strength(z, 4))
    @test nsdiffs(z, 4) == 0
end

@testset "incomplete series as R ($(INC[i, 2]))" for i in 1:size(INC, 1)
    y, x = nums(INC[i, 11]), nums(INC[i, 12])
    m    = parse(Int, INC[i, 3])
    if INC[i, 1] == "ets"
        mod = INC[i, 4] == "" ? nothing : String(INC[i, 4])
        fit = quiet(() -> ets(y; m = m, model = mod))
        fc  = forecast_ets(fit, 6; level = [95])
        @test fit[:method] == INC[i, 5]
    else
        xk  = isempty(x) ? (;) : (; xreg = x[1:length(y)])
        xf  = isempty(x) ? (;) : (; xreg = x[length(y)+1:end])
        fit = quiet(() -> auto_arima(y; m = m, xk...))
        fc  = forecast_arima(fit, 6; level = [95], xf...)
        @test join(fit[:arma][[1, 6, 2, 3, 7, 4]], ",") == INC[i, 5]
    end
    r = [nums(INC[i, k])[1] for k in 6:10]
    @test isnan(r[1]) ? !isfinite(fit[:aicc]) :
          isapprox(fit[:aicc], r[1]; rtol = 1e-6)
    @test same(fc.mean[1],  r[2]) && same(fc.mean[6],  r[3])
    @test same(fc.upper[1], r[4]) && same(fc.upper[6], r[5])
end

@testset "exact series" begin
    # variances of 0 must not become negative by rounding
    y = [50 + 10 * sin(2pi * t / 4) for t in 1:32]
    y[[7, 15]] .= NaN
    fc = forecast_ets(ets(y; m = 4, model = "MNA"), 8; level = [95])
    @test all(isfinite, fc.lower) && all(isfinite, fc.upper)
    # as R's mean(): the residuals of a constant series are exactly 0
    fit = auto_arima(fill(1e-6, 30); m = 1)
    @test fit[:sigma2] == 0 && fit[:aicc] == -Inf
    # the offset of the approximation is NaN: auto.arima() stops, too
    y = repeat([1.0, 4.0, 2.0, 8.0], 60)
    y[[9, 20]] .= NaN
    @test_throws PanelAuto.PanelAutoError auto_arima(y; m = 4)
end

end
