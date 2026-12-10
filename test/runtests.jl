using PanelAuto
using DataFrames
using DelimitedFiles
import Dates
using Logging
using Test

# reference results of R 4.5.3 with forecast 9.0.2 (auto.arima(), ets()) and
# rpanelauto 1.2.0 on the R datasets and three firms of the Grunfeld data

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
    @test isapprox(fc.mean[3], 496.63004678; rtol = 1e-6)
    @test isapprox(fc.upper[3, 2], 551.68873897; rtol = 1e-6)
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

@testset "edge cases as R (forecast 9.0.2)" begin
    # a negative Kalman gain gives NaN (as C's log), not an infinite score
    f = auto_arima(series("ldeaths"); m = 12, approximation = true)
    @test arima_string(f) == "ARIMA(3,0,0)(2,1,0)[12] with drift"
    # a perfect fit has AICc -Inf and is selected, as in R
    e = ets(collect(1.0:36))
    @test e[:method] == "ETS(A,A,N)" && e[:aicc] == -Inf
    @test forecast_ets(e, 12)[:mean] ≈ 37:48
end


@testset "constant and short series as R (forecast 9.0.2)" begin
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

end
