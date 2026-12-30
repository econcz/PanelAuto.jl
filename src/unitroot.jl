################################################################################
# The tests of differencing used by auto.arima() of the R package forecast
# (9.1.0): ndiffs(test = "kpss") with urca::ur.kpss(type = "mu", use.lag =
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
# STL (stl.f of R, with robustness weights)
# ------------------------------------------------------------------------------
function _stlest(y, n, len, ideg, xs, nleft, nright, w, userw, rw)
    # loess estimate at xs from y[nleft:nright]; with userw, the neighborhood
    # weights are multiplied by the robustness weights rw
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
            userw && (w[j] *= rw[j])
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

function _stless(y, n, len, ideg, njump, userw, rw)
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
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res, userw, rw)
            ys[i] = ok ? v : y[i]
        end
    elseif newnj == 1
        nsh = (len + 1) ÷ 2
        nleft, nright = 1, len
        for i in 1:n
            if i > nsh && nright != n
                nleft += 1; nright += 1
            end
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res, userw, rw)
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
            v, ok = _stlest(y, n, len, ideg, i, nleft, nright, res, userw, rw)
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
            v, ok = _stlest(y, n, len, ideg, n, nleft, nright, res, userw, rw)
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

function _stlss(y, n, np_, ns, isdeg, nsjump, userw, rw)
    season = zeros(n + 2np_)
    for j in 1:np_
        k     = (n - j) ÷ np_ + 1
        work1 = [y[(i - 1) * np_ + j] for i in 1:k]
        work3 = userw ? [rw[(i - 1) * np_ + j] for i in 1:k] : ones(k)
        work2 = zeros(k + 2)
        work2[2:k+1] .= _stless(work1, k, ns, isdeg, nsjump, userw, work3)
        work4  = zeros(k)
        nright = min(ns, k)
        v, ok  = _stlest(work1, k, ns, isdeg, 0, 1, nright, work4, userw, work3)
        work2[1] = ok ? v : work2[2]
        nleft  = max(1, k - ns + 1)
        v, ok  = _stlest(work1, k, ns, isdeg, k + 1, nleft, k, work4, userw,
                         work3)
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

# R's psort() of stl.f (partial sorting, Singleton's algorithm), kept exactly,
# as R's robustness weights depend on it: it leaves short segments at the
# start unsorted
function _psort!(a::Vector{Float64}, ind::Vector{Int})
    n, ni = length(a), length(ind)
    (n < 2 || ni == 0) && return a
    il, iu, indl, indu = zeros(Int, 16), zeros(Int, 16), zeros(Int, 16),
                         zeros(Int, 16)
    jl, ju = 1, ni
    indl[1], indu[1] = 1, ni
    i, j, m = 1, n, 1
    k = l = p = 0
    t = 0.0
    @label L161
    i < j && @goto L10
    @label L166
    m -= 1
    m == 0 && return a
    i, j, jl, ju = il[m], iu[m], indl[m], indu[m]
    jl <= ju || @goto L166
    @label L173
    j - i > 10 || @goto L174
    @label L10
    k = i
    ij = (i + j) ÷ 2
    t = a[ij]
    if a[i] > t
        a[ij] = a[i]; a[i] = t; t = a[ij]
    end
    l = j
    if a[j] < t
        a[ij] = a[j]; a[j] = t; t = a[ij]
        if a[i] > t
            a[ij] = a[i]; a[i] = t; t = a[ij]
        end
    end
    @label L181
    l -= 1
    if a[l] <= t
        tt = a[l]
        @label L186
        k += 1
        a[k] >= t || @goto L186
        k > l && @goto L183
        a[l] = a[k]; a[k] = tt
    end
    @goto L181
    @label L183
    indl[m], indu[m] = jl, ju
    p = m
    m += 1
    if l - i <= j - k
        il[p], iu[p] = k, j
        j = l
        @label L193
        jl > ju && @goto L166
        if ind[ju] > j
            ju -= 1
            @goto L193
        end
        indl[p] = ju + 1
    else
        il[p], iu[p] = i, l
        i = k
        @label L200
        jl > ju && @goto L166
        if ind[jl] < i
            jl += 1
            @goto L200
        end
        indu[p] = jl - 1
    end
    @goto L173
    @label L174
    if i != 1
        i -= 1
        @label L209
        i += 1
        i == j && @goto L166
        t = a[i + 1]
        if a[i] > t
            k = i
            @label L216
            a[k + 1] = a[k]
            k -= 1
            t >= a[k] || @goto L216
            a[k + 1] = t
        end
        @goto L209
    end
    @goto L161
end

# R's stl(ts(y, frequency = m), s.window = 11[, robust = TRUE]): the seasonal
# and trend components and the robustness weights (inner = 2 and outer = 0,
# or inner = 1 and outer = 15 with `robust`)
function _stl(y::Vector{Float64}, m::Int; robust::Bool = false)
    n  = length(y)
    ns = 11
    nt = max(3, _nextodd(ceil(1.5 * m / (1 - 1.5 / ns))))
    iseven(nt) && (nt += 1)
    nl = max(3, _nextodd(m))
    iseven(nl) && (nl += 1)
    ni, no = robust ? (1, 15) : (2, 0)
    trend, season, rw = zeros(n), zeros(n), ones(n)
    userw, k = false, 0
    while true
        for _ in 1:ni
            w1 = y .- trend
            w2 = _stlss(w1, n, m, ns, 0, ceil(Int, ns / 10), userw, rw)
            w3 = _stlma(_stlma(_stlma(w2, n + 2m, m), n + m + 1, m), n + 2, 3)
            w1 = _stless(w3, n, nl, 1, ceil(Int, nl / 10), false, rw)
            season = w2[m+1:m+n] .- w1
            trend  = _stless(y .- season, n, nt, 1, ceil(Int, nt / 10),
                             userw, rw)
        end
        k += 1
        k > no && break
        # stlrwt(): bisquare weights of the residuals scaled by 6 MAD
        r    = abs.(y .- trend .- season)
        mid1 = n ÷ 2 + 1
        mid2 = n - mid1 + 1
        rs   = _psort!(copy(r), [mid1, mid2])
        cmad = 3.0 * (rs[mid1] + rs[mid2])
        c9, c1 = 0.999 * cmad, 0.001 * cmad
        rw   = [ri <= c1 ? 1.0 : ri <= c9 ? (1.0 - (ri / cmad)^2)^2 : 0.0
                for ri in r]
        userw = true
    end
    no <= 0 && (rw = ones(n))
    season, trend, rw
end

_approx(tt, idx, v) = [begin
        t <= idx[1] ? v[1] : t >= idx[end] ? v[end] :
        (i = searchsortedlast(idx, t);
         idx[i] == t ? v[i] :
         v[i] + (v[i + 1] - v[i]) * (t - idx[i]) / (idx[i + 1] - idx[i]))
    end for t in tt]

# R's mean() without the missing values: the sum in two passes, so that the
# mean of equal values is exact
function _rmean(x)
    v = filter(!isnan, x)
    isempty(v) && return NaN
    s = sum(v) / length(v)
    isfinite(s) ? s + sum(v .- s) / length(v) : s
end

# the predictions of R's lm(y ~ X) for all rows, estimated on the rows `ok`: a
# column that depends on the columns before it (tolerance 1e-7) is left out, as
# in R's QR decomposition, e.g. if a season is never observed
function _lm_predict(X, y, ok)
    Z    = X[ok, :]
    Q    = zeros(size(Z, 1), 0)
    keep = Int[]
    for j in axes(Z, 2)
        v  = Z[:, j]
        nv = norm(v)
        for _ in 1:2
            v = v .- Q * (Q' * v)
        end
        nr = norm(v)
        if nr > 0 && nr >= 1e-7nv
            Q = hcat(Q, v ./ nr)
            push!(keep, j)
        end
    end
    X[:, keep] * (Z[:, keep] \ y[ok])
end

"""
    na_interp(x, m = 1)

forecast's na.interp(): linear interpolation of missing values for
non-seasonal or short series; otherwise a regression on Fourier terms and a
polynomial trend, a robust STL decomposition, and linear interpolation of the
seasonally adjusted series plus the seasonal component.
"""
function na_interp(x::AbstractVector, m::Int = 1)
    x     = Float64.(collect(x))
    missg = isnan.(x)
    any(missg) || return x
    count(.!missg) < 2 &&
        throw(ArgumentError("need at least two non-missing values to interpolate"))
    orig  = copy(x)
    n     = length(x)
    tt    = collect(1.0:n)
    idx   = tt[.!missg]
    lo, hi = extrema(x[.!missg])
    rng   = hi - lo
    if m <= 1 || count(.!missg) <= 2m
        return _approx(tt, idx, x[.!missg])
    end
    # lm(x ~ fourier(x, K) + poly(tt, degree))
    K    = min(m ÷ 2, 5)
    cols = Vector{Vector{Float64}}([ones(n)])
    for k in 1:K
        p = k / m
        isinteger(2p) || push!(cols, sinpi.(2p .* tt))
        push!(cols, cospi.(2p .* tt))
    end
    deg = min(max(n ÷ 10, 1), 6)
    z   = (tt .- mean(tt)) ./ std(tt; corrected = false)
    # poly(): orthogonal polynomials
    poly = Matrix(qr(reduce(hcat, [z .^ d for d in 0:deg])).Q)[:, 2:deg+1]
    X    = hcat(reduce(hcat, cols), poly)
    x[missg] .= _lm_predict(X, x, .!missg)[missg]
    season, _, _ = _stl(x, m; robust = true)
    sa   = _approx(tt, idx, (x .- season)[.!missg])
    x[missg] .= sa[missg] .+ season[missg]
    if maximum(x) > hi + 0.5rng || minimum(x) < lo - 0.5rng
        return _approx(tt, idx, orig[.!missg])
    end
    x
end

"""
    seasonal_strength(y, m)

forecast's seas.heuristic(): the seasonal strength max(0, min(1, 1 - var(R)
/ var(R + S))) of mstl(), i.e. stl(s.window = 11) for one seasonal period
`m`; missing values are interpolated by na.interp() and left out of the
variances, as in R.
"""
function seasonal_strength(y::AbstractVector, m::Int)
    y     = Float64.(collect(y))
    # stl() of R
    (m < 2 || length(y) <= 2m) &&
        throw(ArgumentError("series is not periodic or has less than two periods"))
    missg = isnan.(y)
    x     = any(missg) ? na_interp(y, m) : y
    season, trend, _ = _stl(x, m)
    rem = (x .- season .- trend)[.!missg]
    s   = season[.!missg]
    max(0.0, min(1.0, 1 - var(rem) / var(rem .+ s)))
end

"""
    nsdiffs(x, m; max_D = 1)

forecast's nsdiffs(test = "seas"): one seasonal difference if the seasonal
strength exceeds 0.64.
"""
# runTests() of nsdiffs(): an error of the test gives no difference
function _seas_test(x, m, D)
    try
        seasonal_strength(x, m) > 0.64
    catch e
        e isa ArgumentError || e isa LinearAlgebra.LAPACKException ||
            e isa LinearAlgebra.SingularException || rethrow()
        @warn "The seasonal unit root test encountered an error when " *
              "testing for seasonal difference $(D + 1): $(sprint(showerror, e)); " *
              "$D seasonal differences will be used."
        false
    end
end

function nsdiffs(x::AbstractVector, m::Int; max_D::Int = 1)
    x = Float64.(collect(x))
    D = 0
    is_constant(x) && return D
    m <= 1 && throw(ArgumentError("Non seasonal data"))
    m >= length(x) && return 0
    dodiff = _seas_test(x, m, D)
    while dodiff && D < max_D
        D += 1
        x  = x[m+1:end] .- x[1:end-m]
        is_constant(x) && return D
        dodiff = (length(x) >= 2m && D < max_D) ?
                 _seas_test(x, m, D) : false
    end
    D
end
