################################################################################
# stats::arima() of R (src/library/stats/R/arima.R and src/arima.c): the exact
# Gaussian likelihood by the Kalman filter of Gardner, Harvey and Phillips
# (1980), the conditional sum of squares, the parameter transforms and the
# CSS-ML fit, ported so that the estimates are those of R
################################################################################

# tanh to (-1, 1), then the Durbin-Levinson recursions to the AR coefficients
# C's log() and sqrt(): NaN for a negative argument (e.g. a negative gain of
# the Kalman filter), which R's optim() rejects, instead of a DomainError
_clog(x::Real)  = x < 0 ? NaN : log(x)
_csqrt(x::Real) = x < 0 ? NaN : sqrt(x)

function _partrans(p::Int, raw::AbstractVector)
    new  = tanh.(Float64.(raw[1:p]))
    work = copy(new)
    for j in 2:p
        a = new[j]
        for k in 1:j-1
            work[k] -= a * new[j - k]
        end
        new[1:j-1] .= work[1:j-1]
    end
    new
end

function _invpartrans(p::Int, phi::AbstractVector)
    new  = Float64.(phi[1:p])
    work = copy(new)
    for j in p:-1:2
        a = new[j]
        for k in 1:j-1
            work[k] = (new[k] + a * new[j - k]) / (1 - a * a)
        end
        new[1:j-1] .= work[1:j-1]
    end
    atanh.(new)
end

"""
    undo_pars(par, arma)

ARIMA_undoPars(): the AR parameters from their transformed values.
"""
function undo_pars(par::AbstractVector, arma::Vector{Int})
    mp, mq, msp = arma[1], arma[2], arma[3]
    res = Float64.(collect(par))
    mp > 0  && (res[1:mp] = _partrans(mp, par))
    v = mp + mq
    msp > 0 && (res[v+1:v+msp] = _partrans(msp, par[v+1:end]))
    res
end

"""
    inv_trans(par, arma)

ARIMA_Invtrans(): the transformed values of the AR parameters.
"""
function inv_trans(par::AbstractVector, arma::Vector{Int})
    mp, mq, msp = arma[1], arma[2], arma[3]
    res = Float64.(collect(par))
    mp > 0  && (res[1:mp] = _invpartrans(mp, par))
    v = mp + mq
    msp > 0 && (res[v+1:v+msp] = _invpartrans(msp, par[v+1:end]))
    res
end

"""
    grad_trans(par, arma)

ARIMA_Gradtrans(): the Jacobian of the AR transformation.
"""
function grad_trans(par::AbstractVector, arma::Vector{Int})
    e = 1e-3
    mp, mq, msp = arma[1], arma[2], arma[3]
    n = length(par)
    A = Matrix{Float64}(I, n, n)
    if mp > 0
        w1 = Float64.(par[1:mp]); w2 = _partrans(mp, w1)
        for i in 1:mp
            w1[i] += e
            A[i, 1:mp] = (_partrans(mp, w1) .- w2) ./ e
            w1[i] -= e
        end
    end
    if msp > 0
        v  = mp + mq
        w1 = Float64.(par[v+1:v+msp]); w2 = _partrans(msp, w1)
        for i in 1:msp
            w1[i] += e
            A[i + v, v+1:v+msp] = (_partrans(msp, w1) .- w2) ./ e
            w1[i] -= e
        end
    end
    A
end

"""
    trans_pars(par, arma, trans) -> (phi, theta)

ARIMA_transPars(): the full AR and MA polynomials of a multiplicative
seasonal ARMA model.
"""
function trans_pars(par::AbstractVector, arma::Vector{Int}, trans::Bool)
    mp, mq, msp, msq, ns = arma[1], arma[2], arma[3], arma[4], arma[5]
    p, q   = mp + ns * msp, mq + ns * msq
    params = Float64.(collect(par))
    if trans
        mp > 0  && (params[1:mp] = _partrans(mp, par))
        v = mp + mq
        msp > 0 && (params[v+1:v+msp] = _partrans(msp, par[v+1:end]))
    end
    phi, theta = zeros(p), zeros(q)
    if ns > 0
        phi[1:mp]   .= params[1:mp]
        theta[1:mq] .= params[mp+1:mp+mq]
        for j in 0:msp-1
            phi[(j + 1) * ns] += params[j + mp + mq + 1]
            for i in 0:mp-1
                phi[(j + 1) * ns + i + 1] -= params[i + 1] *
                                             params[j + mp + mq + 1]
            end
        end
        for j in 0:msq-1
            theta[(j + 1) * ns] += params[j + mp + mq + msp + 1]
            for i in 0:mq-1
                theta[(j + 1) * ns + i + 1] += params[i + mp + 1] *
                                               params[j + mp + mq + msp + 1]
            end
        end
    else
        phi[1:mp]   .= params[1:mp]
        theta[1:mq] .= params[mp+1:mp+mq]
    end
    phi, theta
end

# inclu2() of AS154 (0-based indices as in arima.c)
function _inclu2!(np_::Int, xnext, xrow, ynext, d, rbar, thetab)
    xrow .= xnext
    ithisr = 0
    for i in 0:np_-1
        if xrow[i + 1] != 0.0
            xi  = xrow[i + 1]
            di  = d[i + 1]
            dpi = di + xi * xi
            d[i + 1] = dpi
            cbar = di / dpi
            sbar = xi / dpi
            for k in i+1:np_-1
                xk      = xrow[k + 1]
                rbthis  = rbar[ithisr + 1]
                xrow[k + 1] = xk - xi * rbthis
                rbar[ithisr + 1] = cbar * rbthis + sbar * xk
                ithisr += 1
            end
            xk            = ynext
            ynext         = xk - xi * thetab[i + 1]
            thetab[i + 1] = cbar * thetab[i + 1] + sbar * xk
            di == 0.0 && return
        else
            ithisr = ithisr + np_ - i - 1
        end
    end
end

"""
    get_q0(phi, theta)

getQ0(): the initial state covariance of an ARMA process (Gardner, Harvey
and Phillips, 1980).
"""
function get_q0(phi::AbstractVector, theta::AbstractVector)
    p, q  = length(phi), length(theta)
    r     = max(p, q + 1)
    np_   = r * (r + 1) ÷ 2
    nrbar = np_ * (np_ - 1) ÷ 2
    V     = zeros(np_)
    ind   = 0
    for j in 0:r-1
        vj = j == 0 ? 1.0 : (j - 1 < q ? theta[j] : 0.0)
        for i in j:r-1
            vi = i == 0 ? 1.0 : (i - 1 < q ? theta[i] : 0.0)
            V[ind + 1] = vi * vj
            ind += 1
        end
    end
    P = zeros(r * r)
    r == 1 && return reshape([p == 0 ? 1.0 : 1.0 / (1.0 - phi[1]^2)], 1, 1)
    if p > 0
        rbar   = zeros(nrbar); thetab = zeros(np_)
        xnext  = zeros(np_);   xrow   = zeros(np_)
        ind    = 0
        ind1   = -1
        npr    = np_ - r
        npr1   = npr + 1
        indj   = npr
        ind2   = npr - 1
        for j in 0:r-1
            phij = j < p ? phi[j + 1] : 0.0
            xnext[indj + 1] = 0.0
            indj += 1
            indi  = npr1 + j
            for i in j:r-1
                ynext = V[ind + 1]
                ind  += 1
                phii  = i < p ? phi[i + 1] : 0.0
                if j != r - 1
                    xnext[indj + 1] = -phii
                    if i != r - 1
                        xnext[indi + 1] -= phij
                        ind1 += 1
                        xnext[ind1 + 1] = -1.0
                    end
                end
                xnext[npr + 1] = -phii * phij
                ind2 += 1
                ind2 >= np_ && (ind2 = 0)
                xnext[ind2 + 1] += 1.0
                _inclu2!(np_, xnext, xrow, ynext, P, rbar, thetab)
                xnext[ind2 + 1] = 0.0
                if i != r - 1
                    xnext[indi + 1] = 0.0
                    indi += 1
                    xnext[ind1 + 1] = 0.0
                end
            end
        end
        ithisr = nrbar - 1
        im     = np_ - 1
        for i in 0:np_-1
            bi = thetab[im + 1]
            jm = np_ - 1
            for j in 0:i-1
                bi -= rbar[ithisr + 1] * P[jm + 1]
                ithisr -= 1
                jm     -= 1
            end
            P[im + 1] = bi
            im -= 1
        end
        # re-order P
        ind = npr
        for i in 0:r-1
            xnext[i + 1] = P[ind + 1]
            ind += 1
        end
        ind  = np_ - 1
        ind1 = npr - 1
        for i in 0:npr-1
            P[ind + 1] = P[ind1 + 1]
            ind  -= 1
            ind1 -= 1
        end
        P[1:r] .= xnext[1:r]
    else
        # backsubstitution for a moving average process
        indn = np_
        ind  = np_
        for i in 0:r-1, j in 0:i
            ind -= 1
            P[ind + 1] = V[ind + 1]
            if j != 0
                indn -= 1
                P[ind + 1] += P[indn + 1]
            end
        end
    end
    # unpack to a full matrix (column-major)
    ind = np_
    for i in r-1:-1:1, j in r-1:-1:i
        ind -= 1
        P[r * i + j + 1] = P[ind + 1]
    end
    for i in 0:r-2, j in i+1:r-1
        P[i + r * j + 1] = P[j + r * i + 1]
    end
    reshape(P, r, r)
end

"""
    StateSpace

The state space form of an ARIMA model (R's makeARIMA()): `phi`, `theta`,
`Delta`, `Z`, `a`, `P`, `T`, `V`, `h`, `Pn`.
"""
mutable struct StateSpace
    phi::Vector{Float64}
    theta::Vector{Float64}
    Delta::Vector{Float64}
    Z::Vector{Float64}
    a::Vector{Float64}
    P::Matrix{Float64}
    T::Matrix{Float64}
    V::Matrix{Float64}
    h::Float64
    Pn::Matrix{Float64}
end

Base.copy(m::StateSpace) = StateSpace(copy(m.phi), copy(m.theta),
    copy(m.Delta), copy(m.Z), copy(m.a), copy(m.P), copy(m.T), copy(m.V),
    m.h, copy(m.Pn))

"""
    make_arima(phi, theta, Delta; kappa = 1e6)

makeARIMA(): the state space form with the Gardner (1980) Q0.
"""
function make_arima(phi::AbstractVector, theta::AbstractVector,
                    Delta::AbstractVector; kappa::Real = 1e6)
    phi, theta, Delta = Float64.(phi), Float64.(theta), Float64.(Delta)
    p, q = length(phi), length(theta)
    r    = max(p, q + 1)
    d    = length(Delta)
    rd   = r + d
    Z    = vcat(1.0, zeros(r - 1), Delta)
    T    = zeros(rd, rd)
    p > 0 && (T[1:p, 1] .= phi)
    for i in 2:r
        T[i - 1, i] = 1.0
    end
    if d > 0
        T[r + 1, :] .= Z
        for i in r+2:r+d
            T[i, i - 1] = 1.0
        end
    end
    thetap = q < r - 1 ? vcat(theta, zeros(r - 1 - q)) : theta
    R  = vcat(1.0, thetap, zeros(d))
    V  = R * R'
    Pn = zeros(rd, rd)
    if r > 1
        Pn[1:r, 1:r] .= get_q0(phi, thetap)
    else
        Pn[1, 1] = p > 0 ? 1.0 / (1 - phi[1]^2) : 1.0
    end
    for i in r+1:r+d
        Pn[i, i] = kappa
    end
    StateSpace(phi, thetap, Delta, Z, zeros(rd), zeros(rd, rd), T, V, 0.0, Pn)
end

"""
    arima_like!(y, mod, up = 0) -> (ssq, sumlog, nu, resid)

ARIMA_Like(): the Kalman filter; updates the state `a`, `P` and `Pn` of
`mod` as R does.
"""
function arima_like!(y::AbstractVector, mod::StateSpace, up::Int = 0)
    phi, theta, delta = mod.phi, mod.theta, mod.Delta
    a, P, Pnew = mod.a, mod.P, mod.Pn
    n  = length(y)
    rd = length(a)
    p, q, d = length(phi), length(theta), length(delta)
    r  = rd - d
    sumlog = 0.0; ssq = 0.0; nu = 0
    anew  = zeros(rd); M = zeros(rd); mm = zeros(rd, rd)
    resid = fill(NaN, n)
    for l in 0:n-1
        for i in 0:r-1
            tmp = i < r - 1 ? a[i + 2] : 0.0
            i < p && (tmp += phi[i + 1] * a[1])
            anew[i + 1] = tmp
        end
        if d > 0
            for i in r+1:rd-1
                anew[i + 1] = a[i]
            end
            tmp = a[1]
            for i in 0:d-1
                tmp += delta[i + 1] * a[r + i + 1]
            end
            anew[r + 1] = tmp
        end
        if l > up
            if d == 0
                for i in 0:r-1
                    vi = i == 0 ? 1.0 : (i - 1 < q ? theta[i] : 0.0)
                    for j in 0:r-1
                        tmp = j == 0 ? vi : (j - 1 < q ? vi * theta[j] : 0.0)
                        (i < p && j < p) && (tmp += phi[i+1] * phi[j+1] * P[1, 1])
                        (i < r - 1 && j < r - 1) && (tmp += P[i + 2, j + 2])
                        (i < p && j < r - 1) && (tmp += phi[i + 1] * P[j + 2, 1])
                        (j < p && i < r - 1) && (tmp += phi[j + 1] * P[i + 2, 1])
                        Pnew[i + 1, j + 1] = tmp
                    end
                end
            else
                # mm = TP
                for i in 0:r-1, j in 0:rd-1
                    tmp = 0.0
                    i < p     && (tmp += phi[i + 1] * P[1, j + 1])
                    i < r - 1 && (tmp += P[i + 2, j + 1])
                    mm[i + 1, j + 1] = tmp
                end
                for j in 0:rd-1
                    tmp = P[1, j + 1]
                    for k in 0:d-1
                        tmp += delta[k + 1] * P[r + k + 1, j + 1]
                    end
                    mm[r + 1, j + 1] = tmp
                end
                for i in 1:d-1, j in 0:rd-1
                    mm[r + i + 1, j + 1] = P[r + i, j + 1]
                end
                # Pnew = mm T'
                for i in 0:r-1, j in 0:rd-1
                    tmp = 0.0
                    i < p     && (tmp += phi[i + 1] * mm[j + 1, 1])
                    i < r - 1 && (tmp += mm[j + 1, i + 2])
                    Pnew[j + 1, i + 1] = tmp
                end
                for j in 0:rd-1
                    tmp = mm[j + 1, 1]
                    for k in 0:d-1
                        tmp += delta[k + 1] * mm[j + 1, r + k + 1]
                    end
                    Pnew[j + 1, r + 1] = tmp
                end
                for i in 1:d-1, j in 0:rd-1
                    Pnew[j + 1, r + i + 1] = mm[j + 1, r + i]
                end
                for i in 0:q
                    vi = i == 0 ? 1.0 : theta[i]
                    for j in 0:q
                        Pnew[i + 1, j + 1] += vi * (j == 0 ? 1.0 : theta[j])
                    end
                end
            end
        end
        if !isnan(y[l + 1])
            res = y[l + 1] - anew[1]
            for i in 0:d-1
                res -= delta[i + 1] * anew[r + i + 1]
            end
            for i in 0:rd-1
                tmp = Pnew[i + 1, 1]
                for j in 0:d-1
                    tmp += Pnew[i + 1, r + j + 1] * delta[j + 1]
                end
                M[i + 1] = tmp
            end
            gain = M[1]
            for j in 0:d-1
                gain += delta[j + 1] * M[r + j + 1]
            end
            if gain < 1e4
                nu     += 1
                ssq    += res * res / gain
                sumlog += _clog(gain)
            end
            resid[l + 1] = res / _csqrt(gain)
            for i in 1:rd
                a[i] = anew[i] + M[i] * res / gain
            end
            for i in 1:rd, j in 1:rd
                P[i, j] = Pnew[i, j] - M[i] * M[j] / gain
            end
        else
            a .= anew
            P .= Pnew
        end
    end
    ssq, sumlog, nu, resid
end

"""
    arima_css(y, arma, phi, theta, ncond) -> (sigma2, resid)

ARIMA_CSS(): the conditional sum of squares (with differencing).
"""
function arima_css(y::AbstractVector, arma::Vector{Int}, phi::AbstractVector,
                   theta::AbstractVector, ncond::Int)
    n = length(y)
    w = Float64.(collect(y))
    for _ in 1:arma[6], l in n:-1:2
        w[l] -= w[l - 1]
    end
    ns = arma[5]
    for _ in 1:arma[7], l in n:-1:ns+1
        w[l] -= w[l - ns]
    end
    p, q  = length(phi), length(theta)
    resid = zeros(n)
    ssq   = 0.0; nu = 0
    for l in ncond:n-1
        tmp = w[l + 1]
        for j in 0:p-1
            tmp -= phi[j + 1] * w[l - j]
        end
        for j in 0:min(l - ncond, q)-1
            tmp -= theta[j + 1] * resid[l - j]
        end
        resid[l + 1] = tmp
        if !isnan(tmp)
            nu  += 1
            ssq += tmp * tmp
        end
    end
    ssq / nu, resid
end

"""
    kalman_forecast(n_ahead, mod) -> (pred, var)

KalmanFore(): point forecasts and their variances (unscaled).
"""
function kalman_forecast(n_ahead::Int, mod::StateSpace)
    a, P = copy(mod.a), copy(mod.P)
    fc, var = zeros(n_ahead), zeros(n_ahead)
    for l in 1:n_ahead
        a      = mod.T * a
        fc[l]  = dot(a, mod.Z)
        P      = mod.T * P * mod.T' + mod.V
        var[l] = mod.h + dot(mod.Z, P * mod.Z)
    end
    fc, var
end

# roots of 1 + c1 z + c2 z^2 + ... (increasing powers, as R's polyroot)
function _polyroot(c::AbstractVector)
    c = Float64.(collect(c))
    while length(c) > 1 && c[end] == 0.0
        pop!(c)
    end
    k = length(c) - 1
    k == 0 && return ComplexF64[]
    C = zeros(k, k)                                 # companion matrix
    C[1, :] .= -c[k:-1:1] ./ c[k + 1]
    for i in 2:k
        C[i, i - 1] = 1.0
    end
    eigvals(C)
end

function _ar_check(ar::AbstractVector)
    v = vcat(1.0, -Float64.(ar))
    p = findlast(!=(0.0), v) - 1
    p == 0 && return true
    all(abs.(_polyroot(v[1:p + 1])) .> 1)
end

"""
    ma_invert(ma)

maInvert(): reflect the roots of an MA polynomial inside the unit circle.
"""
function ma_invert(ma::AbstractVector)
    ma = Float64.(collect(ma))
    q  = length(ma)
    q0 = findlast(!=(0.0), vcat(1.0, ma)) - 1
    q0 == 0 && return ma
    roots = _polyroot(vcat(1.0, ma[1:q0]))
    ind   = abs.(roots) .< 1
    any(ind) || return ma
    q0 == 1 && return vcat(1.0 / ma[1], zeros(q - q0))
    roots[ind] = 1.0 ./ roots[ind]
    x = ComplexF64[1.0]
    for rt in roots
        x = vcat(x, 0) .- vcat(0, x) ./ rt
    end
    vcat(real.(x[2:end]), zeros(q - q0))
end

# R's solve(): an error if A is exactly or computationally singular
# (reciprocal condition number below .Machine$double.eps)
function _solve_r(A::AbstractMatrix, B = nothing)
    A = Matrix{Float64}(A)
    F = lu(A; check = false)
    any(iszero, diag(F.U)) &&
        throw(SingularException(findfirst(iszero, diag(F.U))))
    rc = LAPACK.gecon!('1', copy(F.factors), opnorm(A, 1))
    rc < eps(Float64) &&
        throw(PanelAutoError("system is computationally singular"))
    B === nothing ? inv(F) : F \ B
end

"""
    ArimaFit

A fitted ARIMA model, the equivalent of R's "Arima" object; a `Dict` with
`:coef`, `:coef_names`, `:sigma2`, `:var_coef`, `:mask`, `:loglik`, `:aic`,
`:arma` (p, q, P, Q, m, d, D), `:residuals`, `:nobs`, `:model`, `:code`,
`:n_cond`, `:method`; after `auto_arima`, also `:bic`, `:aicc`, `:xreg`, `:x`,
`:fitted`.
"""
struct ArimaFit
    d::Dict{Symbol, Any}
end
Base.getindex(f::ArimaFit, k::Symbol) = f.d[k]
Base.setindex!(f::ArimaFit, v, k::Symbol) = (f.d[k] = v)
Base.get(f::ArimaFit, k::Symbol, default) = get(f.d, k, default)
Base.haskey(f::ArimaFit, k::Symbol) = haskey(f.d, k)
Base.getproperty(f::ArimaFit, k::Symbol) =
    k === :d ? getfield(f, :d) : getfield(f, :d)[k]
Base.show(io::IO, f::ArimaFit) = print(io, "ArimaFit(", arima_string(f), ")")

function _diff(x::AbstractArray, lag::Int = 1, differences::Int = 1)
    y = Float64.(collect(x))
    for _ in 1:differences
        size(y, 1) <= lag && return y[1:0, :]
        y = ndims(y) == 1 ? y[lag+1:end] .- y[1:end-lag] :
                            y[lag+1:end, :] .- y[1:end-lag, :]
    end
    y
end

# lm(y ~ X - 1, na.action = na.omit): coefficients, standard errors, rank
function _lm(y::AbstractVector, X::AbstractMatrix)
    ok = .!isnan.(y) .& vec(.!any(isnan.(X); dims = 2))
    y, X = y[ok], X[ok, :]
    n, k = size(X)
    n == 0 && return zeros(k), zeros(k), 0
    F    = qr(X, ColumnNorm())
    R    = F.R
    tol  = 1e-7 * abs(R[1, 1])
    rank = count(abs.(diag(R)) .> tol)
    coef = fill(NaN, k); se = fill(NaN, k)
    rank == 0 && return coef, se, 0
    piv  = F.p
    Qy   = (F.Q' * y)[1:rank]
    b    = UpperTriangular(R[1:rank, 1:rank]) \ Qy
    coef[piv[1:rank]] = b
    res  = y .- X[:, piv[1:rank]] * b
    df   = n - rank
    s2   = df > 0 ? dot(res, res) / df : NaN
    Rinv = inv(UpperTriangular(R[1:rank, 1:rank]))
    se[piv[1:rank]] = sqrt.(s2 .* vec(sum(abs2, Rinv; dims = 2)))
    coef, se, rank
end

"""
    arima(x; order = (0, 0, 0), seasonal = (0, 0, 0), period = 1,
          xreg = nothing, include_mean = true, transform_pars = true,
          fixed = nothing, init = nothing, method = "CSS-ML",
          n_cond = nothing, kappa = 1e6, xreg_names = nothing)

Fit an ARIMA(p,d,q)(P,D,Q)[period] model by exact maximum likelihood,
conditional sum of squares or CSS-ML, as R's `stats::arima()`. Missing values
are `NaN`. Returns an [`ArimaFit`](@ref).
"""
function arima(x::AbstractVector; order = (0, 0, 0), seasonal = (0, 0, 0),
               period::Integer = 1, xreg = nothing, include_mean::Bool = true,
               transform_pars::Bool = true, fixed = nothing, init = nothing,
               method::AbstractString = "CSS-ML", n_cond = nothing,
               kappa::Real = 1e6, xreg_names = nothing)
    x = Float64.(collect(x))
    n = length(x)
    period = period <= 0 ? 1 : Int(period)
    arma  = Int[order[1], order[3], seasonal[1], seasonal[3], period,
                order[2], seasonal[2]]
    narma = sum(arma[1:4])
    Delta = [1.0]
    for _ in 1:order[2]
        Delta = _conv(Delta, [1.0, -1.0])
    end
    for _ in 1:seasonal[2]
        Delta = _conv(Delta, vcat(1.0, zeros(period - 1), -1.0))
    end
    Delta  = -Delta[2:end]
    nd     = order[2] + seasonal[2]
    n_used = count(!isnan, x) - length(Delta)
    if xreg === nothing
        ncxreg = 0; X = zeros(n, 0); cn = String[]
    else
        X = reshape(Float64.(collect(xreg)), n, :)
        ncxreg = size(X, 2)
        cn = xreg_names !== nothing ? String.(collect(xreg_names)) :
             (ncxreg == 1 ? ["xreg"] : ["xreg$i" for i in 1:ncxreg])
    end
    if include_mean && nd == 0
        X = hcat(ones(n), X); cn = vcat("intercept", cn); ncxreg += 1
    end
    if method == "CSS-ML"
        (any(isnan, x) || (ncxreg > 0 && any(isnan, X))) && (method = "ML")
    end
    ncond = 0
    if method in ("CSS", "CSS-ML")
        ncond  = order[2] + seasonal[2] * period
        ncond1 = order[1] + period * seasonal[1]
        ncond += n_cond === nothing ? ncond1 : max(n_cond, ncond1)
    end
    fixed = fixed === nothing ? fill(NaN, narma + ncxreg) :
            Float64.(collect(fixed))
    length(fixed) == narma + ncxreg ||
        throw(PanelAutoError("wrong length for 'fixed'"))
    mask     = isnan.(fixed)
    no_optim = !any(mask)
    no_optim && (transform_pars = false)
    if transform_pars
        ind = vcat(1:arma[1], arma[1]+arma[2]+1:arma[1]+arma[2]+arma[3])
        if any(.!mask[ind])
            @warn "some AR parameters were fixed: setting transform_pars = false"
            transform_pars = false
        end
    end
    init0, parscale = zeros(narma), ones(narma)
    Sv, orig_xreg = nothing, true
    if ncxreg > 0
        orig_xreg = ncxreg == 1 || any(.!mask[narma+1:end])
        if !orig_xreg
            ok = vec(.!any(isnan.(X); dims = 2))
            Sv = svd(X[ok, :]).V
            X  = X * Sv
        end
        dx, dX = x, X
        if order[2] > 0
            dx = _diff(dx, 1, order[2]); dX = _diff(dX, 1, order[2])
        end
        if period > 1 && seasonal[2] > 0
            dx = _diff(dx, period, seasonal[2]); dX = _diff(dX, period, seasonal[2])
        end
        rank = 0
        if length(dx) > size(dX, 2)
            coef_lm, se_lm, rank = _lm(dx, dX)
        end
        rank == 0 && ((coef_lm, se_lm, rank) = _lm(x, X))
        isna   = isnan.(x) .| vec(any(isnan.(X); dims = 2))
        n_used = count(!, isna) - length(Delta)
        init0    = vcat(init0, coef_lm)
        parscale = vcat(parscale, 10 .* se_lm)
    end
    n_used <= 0 && throw(PanelAutoError("too few non-missing observations"))
    if init !== nothing
        init = Float64.(collect(init))
        length(init) == length(init0) ||
            throw(PanelAutoError("'init' is of the wrong length"))
        init[isnan.(init)] .= init0[isnan.(init)]
        if method == "ML"
            arma[1] > 0 && !_ar_check(init[1:arma[1]]) &&
                throw(PanelAutoError("non-stationary AR part"))
            sa = arma[1]+arma[2]+1:arma[1]+arma[2]+arma[3]
            arma[3] > 0 && !_ar_check(init[sa]) &&
                throw(PanelAutoError("non-stationary seasonal AR part"))
            transform_pars && (init = inv_trans(init, arma))
        end
    else
        init = copy(init0)
    end
    coef   = copy(fixed)
    pscale = parscale[mask]
    xr(par) = ncxreg > 0 ? X * par[narma+1:narma+ncxreg] : 0.0

    function arma_css(p)
        par = copy(fixed); par[mask] = p
        phi, theta = trans_pars(par, arma, false)
        s2, _ = arima_css(x .- xr(par), arma, phi, theta, ncond)
        0.5 * _clog(s2)
    end

    base = Ref{StateSpace}()
    function up_arima(phi, theta)
        # upARIMA() on a copy of the model of makeARIMA() (R's copy semantics)
        z = copy(base[])
        p, q = length(phi), length(theta)
        z.phi, z.theta = phi, theta
        r = max(p, q + 1)
        p > 0 && (z.T[1:p, 1] .= phi)
        if r > 1
            z.Pn[1:r, 1:r] .= get_q0(phi, theta)
        else
            z.Pn[1, 1] = p > 0 ? 1.0 / (1 - phi[1]^2) : 1.0
        end
        fill!(z.a, 0.0)
        z
    end

    function arma_fn(p, trans)
        par = copy(coef); par[mask] = p
        phi, theta = trans_pars(par, arma, trans)
        z = try
            up_arima(phi, theta)
        catch
            return floatmax(Float64)
        end
        ssq, sumlog, nu, _ = arima_like!(x .- xr(par), z, 0)
        s2 = ssq / nu
        0.5 * (_clog(s2) + sumlog / nu)
    end

    local res, var, mod, sigma2, resid
    if method == "CSS"
        res = no_optim ? (par = Float64[], value = arma_css(Float64[]),
                          convergence = 0, hessian = zeros(0, 0)) :
              optim(init[mask], arma_css; hessian = true, parscale = pscale)
        res.convergence > 0 &&
            @warn "possible convergence problem: optim gave code = $(res.convergence)"
        coef[mask] = res.par
        phi, theta = trans_pars(coef, arma, false)
        mod = make_arima(phi, theta, Delta; kappa = kappa)
        xx  = x .- xr(coef)
        arima_like!(xx, mod, 0)
        sigma2, resid = arima_css(xx, arma, phi, theta, ncond)
        var = no_optim ? zeros(0, 0) : _solve_r(res.hessian .* n_used)
    else
        if method == "CSS-ML"
            res = no_optim ? (par = Float64[], value = arma_css(Float64[]),
                              convergence = 0) :
                  optim(init[mask], arma_css; parscale = pscale)
            res.convergence == 0 && (init[mask] = res.par)
            arma[1] > 0 && !_ar_check(init[1:arma[1]]) &&
                throw(PanelAutoError("non-stationary AR part from CSS"))
            sa = arma[1]+arma[2]+1:arma[1]+arma[2]+arma[3]
            arma[3] > 0 && !_ar_check(init[sa]) &&
                throw(PanelAutoError("non-stationary seasonal AR part from CSS"))
            ncond = 0
        end
        if transform_pars
            init = inv_trans(init, arma)
            if arma[2] > 0
                ind = arma[1]+1:arma[1]+arma[2]
                init[ind] = ma_invert(init[ind])
            end
            if arma[4] > 0
                s   = sum(arma[1:3])
                ind = s+1:s+arma[4]
                init[ind] = ma_invert(init[ind])
            end
        end
        phi, theta = trans_pars(init, arma, transform_pars)
        base[] = make_arima(phi, theta, Delta; kappa = kappa)
        res = no_optim ? (par = Float64[], value = arma_fn(Float64[], transform_pars),
                          convergence = 0, hessian = zeros(0, 0)) :
              optim(init[mask], p -> arma_fn(p, transform_pars);
                    hessian = true, parscale = pscale)
        res.convergence > 0 &&
            @warn "possible convergence problem: optim gave code = $(res.convergence)"
        coef[mask] = res.par
        if transform_pars
            if arma[2] > 0
                ind = arma[1]+1:arma[1]+arma[2]
                all(mask[ind]) && (coef[ind] = ma_invert(coef[ind]))
            end
            if arma[4] > 0
                s   = sum(arma[1:3])
                ind = s+1:s+arma[4]
                all(mask[ind]) && (coef[ind] = ma_invert(coef[ind]))
            end
            if any(coef[mask] .!= res.par)          # re-fit (maxit = 0)
                fn  = p -> arma_fn(p, true)
                res = (par = coef[mask], value = fn(coef[mask]),
                       convergence = res.convergence,
                       hessian = optimhess(coef[mask], fn; parscale = pscale))
            end
            A   = grad_trans(coef, arma)[mask, mask]
            var = A' * _solve_r(res.hessian .* n_used, A)
            coef = undo_pars(coef, arma)
        else
            var = no_optim ? zeros(0, 0) : _solve_r(res.hessian .* n_used)
        end
        phi, theta = trans_pars(coef, arma, false)
        mod = make_arima(phi, theta, Delta; kappa = kappa)
        ssq, _, _, resid = arima_like!(x .- xr(coef), mod, 0)
        sigma2 = ssq / n_used
    end
    value = 2 * n_used * res.value + n_used + n_used * log(2π)
    aic   = method != "CSS" ? value + 2 * count(mask) + 2 : NaN
    nm = vcat(["ar$i" for i in 1:arma[1]], ["ma$i" for i in 1:arma[2]],
              ["sar$i" for i in 1:arma[3]], ["sma$i" for i in 1:arma[4]])
    if ncxreg > 0
        nm = vcat(nm, cn)
        if !orig_xreg
            ind = narma+1:narma+ncxreg
            coef[ind] = Sv * coef[ind]
            A = Matrix{Float64}(I, narma + ncxreg, narma + ncxreg)
            A[ind, ind] = Sv
            A = A[mask, mask]
            var = A * var * A'
        end
    end
    ArimaFit(Dict{Symbol, Any}(:coef => coef, :coef_names => nm,
        :sigma2 => sigma2, :var_coef => var, :mask => mask,
        :loglik => -0.5 * value, :aic => aic, :arma => arma,
        :residuals => resid, :code => res.convergence, :n_cond => ncond,
        :nobs => n_used, :model => mod, :method => method))
end

_conv(a::AbstractVector, b::AbstractVector) =
    [sum(a[i] * b[k - i + 1] for i in max(1, k - length(b) + 1):min(k, length(a)))
     for k in 1:length(a) + length(b) - 1]

"""
    arima_string(fit; padding = false)

arima.string(): e.g. `"ARIMA(2,1,1)(0,1,0)[12] with drift"`.
"""
function arima_string(fit::ArimaFit; padding::Bool = false)
    a = fit[:arma]
    o = (a[1], a[6], a[2], a[3], a[7], a[4], a[5])
    m = o[7]
    s = "ARIMA($(o[1]),$(o[2]),$(o[3]))"
    (m > 1 && o[4] + o[5] + o[6] > 0) && (s *= "($(o[4]),$(o[5]),$(o[6]))[$m]")
    if padding && m > 1 && o[4] + o[5] + o[6] == 0
        s *= "         " * (m <= 9 ? " " : m <= 99 ? "  " : "   ")
    end
    names = fit[:coef_names]
    xreg  = get(fit, :xreg, nothing)
    if xreg !== nothing
        s = (size(xreg, 2) == 1 && "drift" in names) ?
            s * " with drift        " : "Regression with $s errors"
    elseif "constant" in names || "intercept" in names
        s *= " with non-zero mean"
    elseif o[2] == 0 && o[5] == 0
        s *= " with zero mean    "
    else
        s *= "                   "
    end
    padding ? s : rstrip(s)
end
