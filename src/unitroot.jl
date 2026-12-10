################################################################################
# The tests of differencing used by auto.arima() of the R package forecast
# (9.0): ndiffs(test = "kpss") with urca::ur.kpss(type = "mu", use.lag =
# trunc(3 * sqrt(n) / 13)) and nsdiffs(test = "seas"), the seasonal strength
# of an STL decomposition (mstl() = stl(s.window = 11), Cleveland et al.,
# 1990) above 0.64
################################################################################

"""
    is_constant(x)

forecast's is.constant(): all.equal(x, rep(x[1], length(x))), i.e. a mean
relative difference of at most 1.5e-8.
"""
function is_constant(x::AbstractArray)
    x = Float64.(vec(collect(x)))
    # a missing value differs from a number in all.equal(): a series with
    # missing values is constant only if all values are missing
    any(isnan, x) && return all(isnan, x)
    length(x) <= 1 && return true
    out = x .== x[1]
    all(out) && return true
    t  = x[.!out]
    xy = sum(abs.(t .- x[1])) / length(t)
    xn = sum(abs.(t)) / length(t)
    (isfinite(xn) && xn > 1.5e-8) && (xy /= xn)
    xy <= 1.5e-8
end

"""
    kpss_stat(x)

The KPSS statistic of urca::ur.kpss(x, type = "mu", use.lag =
trunc(3 * sqrt(n) / 13)) (Kwiatkowski et al., 1992).
"""
function kpss_stat(x::AbstractVector)
    n  = length(x)
    l  = trunc(Int, 3 * sqrt(n) / 13)
    e  = x .- mean(x)
    S  = cumsum(e)
    s2 = sum(abs2, e) / n
    out = 0.0
    for i in 1:l
        out += (1 - i / (l + 1)) * dot(e[i+1:n], e[1:n-i])
    end
    (sum(abs2, S) / n^2) / (s2 + 2 / n * out)
end

"""
    kpss_pvalue(stat)

approx(cval, c(0.10, 0.05, 0.025, 0.01), xout = stat, rule = 2) with the
critical values 0.347, 0.463, 0.574 and 0.739 of the level test.
"""
function kpss_pvalue(stat::Real)
    cv = (0.347, 0.463, 0.574, 0.739)
    pv = (0.10, 0.05, 0.025, 0.01)
    stat <= cv[1] && return pv[1]
    stat >= cv[4] && return pv[4]
    for i in 1:3
        stat <= cv[i + 1] &&
            return pv[i] + (pv[i + 1] - pv[i]) * (stat - cv[i]) /
                   (cv[i + 1] - cv[i])
    end
    pv[4]
end

"""
    ndiffs(x; alpha = 0.05, max_d = 2)

forecast's ndiffs(test = "kpss"): the number of first differences that make
the series level-stationary by the KPSS test at `alpha`.
"""
function ndiffs(x::AbstractVector; alpha::Real = 0.05, max_d::Int = 2)
    alpha = clamp(alpha, 0.01, 0.1)
    x = filter(!isnan, Float64.(collect(x)))
    d = 0
    is_constant(x) && return d
    dodiff = kpss_pvalue(kpss_stat(x)) < alpha
    while dodiff && d < max_d
        d += 1
        x  = diff(x)
        is_constant(x) && return d
        dodiff = kpss_pvalue(kpss_stat(x)) < alpha
    end
    d
end

# ------------------------------------------------------------------------------
# STL (stl.f of R, without robustness weights)
# ------------------------------------------------------------------------------
function _stlest(y, n, len, ideg, xs, nleft, nright, w)
    rng = n - 1.0
    h   = Float64(max(xs - nleft, nright - xs))
    len > n && (h += (len - n) ÷ 2)
    h9, h1 = 0.999 * h, 0.001 * h
    a = 0.0
    for j in nleft:nright
        w[j] = 0.0
        r = abs(j - xs)
        if r <= h9
            w[j] = r <= h1 ? 1.0 : (1.0 - (r / h)^3)^3
            a += w[j]
        end
    end
    a <= 0.0 && return NaN, false
    for j in nleft:nright
        w[j] /= a
    end
    if h > 0.0 && ideg > 0
        a = 0.0
        for j in nleft:nright; a += w[j] * j; end
        b = xs - a
        c = 0.0
        for j in nleft:nright; c += w[j] * (j - a)^2; end
        if sqrt(c) > 0.001 * rng
            b /= c
            for j in nleft:nright; w[j] *= b * (j - a) + 1.0; end
        end
    end
    ys = 0.0
    for j in nleft:nright; ys += w[j] * y[j]; end
    ys, true
end

function _stless(y, n, len, ideg, njump)
    ys, res = zeros(n), zeros(n)
    if n < 2
        ys[1] = y[1]
        return ys
    end
    newnj = min(njump, n - 1)
    nleft = nright = 0
    if len >= n
        nleft, nright = 1, n
        for i in 1:newnj:n
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res)
            ys[i] = ok ? v : y[i]
        end
    elseif newnj == 1
        nsh = (len + 1) ÷ 2
        nleft, nright = 1, len
        for i in 1:n
            if i > nsh && nright != n
                nleft += 1; nright += 1
            end
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res)
            ys[i] = ok ? v : y[i]
        end
    else
        nsh = (len + 1) ÷ 2
        for i in 1:newnj:n
            if i < nsh
                nleft, nright = 1, len
            elseif i >= n - nsh + 1
                nleft, nright = n - len + 1, n
            else
                nleft, nright = i - nsh + 1, len + i - nsh
            end
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res)
            ys[i] = ok ? v : y[i]
        end
    end
    if newnj != 1
        for i in 1:newnj:n-newnj
            delta = (ys[i + newnj] - ys[i]) / newnj
            for j in i+1:i+newnj-1
                ys[j] = ys[i] + delta * (j - i)
            end
        end
        k = ((n - 1) ÷ newnj) * newnj + 1
        if k != n
            v, ok = _stlest(y, n, len, ideg, n, nleft, nright, res)
            ys[n] = ok ? v : y[n]
            if k != n - 1
                delta = (ys[n] - ys[k]) / (n - k)
                for j in k+1:n-1
                    ys[j] = ys[k] + delta * (j - k)
                end
            end
        end
    end
    ys
end

function _stlss(y, n, np_, ns, isdeg, nsjump)
    season = zeros(n + 2np_)
    for j in 1:np_
        k     = (n - j) ÷ np_ + 1
        work1 = [y[(i - 1) * np_ + j] for i in 1:k]
        work2 = zeros(k + 2)
        work2[2:k+1] .= _stless(work1, k, ns, isdeg, nsjump)
        work4  = zeros(k)
        nright = min(ns, k)
        v, ok  = _stlest(work1, k, ns, isdeg, 0, 1, nright, work4)
        work2[1] = ok ? v : work2[2]
        nleft  = max(1, k - ns + 1)
        v, ok  = _stlest(work1, k, ns, isdeg, k + 1, nleft, k, work4)
        work2[k + 2] = ok ? v : work2[k + 1]
        for mm in 1:k+2
            season[(mm - 1) * np_ + j] = work2[mm]
        end
    end
    season
end

function _stlma(x, n, len)
    newn = n - len + 1
    ave  = zeros(newn)
    v    = sum(x[1:len])
    ave[1] = v / len
    for j in 2:newn
        v -= x[j - 1]
        v += x[len + j - 1]
        ave[j] = v / len
    end
    ave
end

function _nextodd(x::Real)
    y = round(Int, x)                     # rounds half to even, as R
    isodd(y) ? y : y + 1
end

"""
    seasonal_strength(y, m)

forecast's seas.heuristic(): the seasonal strength max(0, min(1, 1 - var(R)
/ var(R + S))) of mstl(), i.e. stl(s.window = 11) for one seasonal period
`m`.
"""
function seasonal_strength(y::AbstractVector, m::Int)
    y  = Float64.(collect(y))
    n  = length(y)
    ns = 11
    nt = max(3, _nextodd(ceil(1.5 * m / (1 - 1.5 / ns))))
    iseven(nt) && (nt += 1)
    nl = max(3, _nextodd(m))
    iseven(nl) && (nl += 1)
    trend  = zeros(n)
    season = zeros(n)
    for _ in 1:2
        w1 = y .- trend
        w2 = _stlss(w1, n, m, ns, 0, ceil(Int, ns / 10))
        w3 = _stlma(_stlma(_stlma(w2, n + 2m, m), n + m + 1, m), n + 2, 3)
        w1 = _stless(w3, n, nl, 1, ceil(Int, nl / 10))
        season = w2[m+1:m+n] .- w1
        trend  = _stless(y .- season, n, nt, 1, ceil(Int, nt / 10))
    end
    rem = y .- season .- trend
    max(0.0, min(1.0, 1 - var(rem) / var(rem .+ season)))
end

"""
    nsdiffs(x, m; max_D = 1)

forecast's nsdiffs(test = "seas"): one seasonal difference if the seasonal
strength exceeds 0.64.
"""
function nsdiffs(x::AbstractVector, m::Int; max_D::Int = 1)
    x = Float64.(collect(x))
    D = 0
    is_constant(x) && return D
    m <= 1 && throw(ArgumentError("Non seasonal data"))
    m >= length(x) && return 0
    dodiff = seasonal_strength(x, m) > 0.64
    while dodiff && D < max_D
        D += 1
        x  = x[m+1:end] .- x[1:end-m]
        is_constant(x) && return D
        dodiff = (length(x) >= 2m && D < max_D) ?
                 seasonal_strength(x, m) > 0.64 : false
    end
    D
end
