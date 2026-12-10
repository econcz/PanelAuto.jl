################################################################################
# R's optim() (src/appl/optim.c, src/library/stats/src/optim.c): the BFGS
# variable-metric method (vmmin), the Nelder-Mead simplex (nmmin), the
# central-difference gradient of fmingr() and the Hessian of optimhess(),
# ported line by line so that the iterates are the same as in R
################################################################################
const _STEPREDN = 0.2
const _ACCTOL   = 0.0001
const _RELTEST  = 10.0
const _BIG      = 1.0e+35
const _RELTOL   = sqrt(eps(Float64))

# fmingr(): central differences with steps ndeps on the scaled parameters
function _numgrad(fn, p::Vector{Float64}, parscale::Vector{Float64},
                  ndeps::Vector{Float64})
    n  = length(p)
    df = Vector{Float64}(undef, n)
    x  = p .* parscale
    for i in 1:n
        e      = ndeps[i]
        x1     = copy(x); x1[i] = (p[i] + e) * parscale[i]
        x2     = copy(x); x2[i] = (p[i] - e) * parscale[i]
        df[i]  = (Float64(fn(x1)) - Float64(fn(x2))) / (2 * e)
        isfinite(df[i]) ||
            throw(DomainError(df[i], "non-finite finite-difference value"))
    end
    df
end

"""
    vmmin(b, fminfn, fmingr; maxit = 100, abstol = -Inf, reltol = √eps)

BFGS variable-metric minimizer of R. Returns `(b, Fmin, fail, fncount,
grcount)`.
"""
function vmmin(b0::AbstractVector, fminfn, fmingr; maxit::Int = 100,
               abstol::Real = -Inf, reltol::Real = _RELTOL)
    b = Float64.(collect(b0))
    n = length(b)
    maxit <= 0 && return b, fminfn(b), 0, 0, 0
    f = fminfn(b)
    isfinite(f) || throw(DomainError(f, "initial value in 'vmmin' is not finite"))
    Fmin      = f
    funcount  = gradcount = 1
    g         = fmingr(b)
    iter      = 1
    ilast     = gradcount
    B         = zeros(n, n)
    t         = zeros(n); X = zeros(n); c = zeros(n)
    count     = 0
    while true
        if ilast == gradcount
            fill!(B, 0.0)
            for i in 1:n; B[i, i] = 1.0; end
        end
        X .= b
        c .= g
        gradproj = 0.0
        for i in 1:n
            s = 0.0
            for j in 1:i;     s -= B[i, j] * g[j]; end
            for j in i+1:n;   s -= B[j, i] * g[j]; end
            t[i]      = s
            gradproj += s * g[i]
        end
        if gradproj < 0.0                           # downhill direction
            steplength = 1.0
            accpoint   = false
            while true
                count = 0
                for i in 1:n
                    b[i] = X[i] + steplength * t[i]
                    _RELTEST + X[i] == _RELTEST + b[i] && (count += 1)
                end
                if count < n
                    f         = fminfn(b)
                    funcount += 1
                    accpoint  = isfinite(f) &&
                                f <= Fmin + gradproj * steplength * _ACCTOL
                    accpoint || (steplength *= _STEPREDN)
                end
                (count == n || accpoint) && break
            end
            enough = (f > abstol) &&
                     abs(f - Fmin) > reltol * (abs(Fmin) + reltol)
            if !enough                              # small or no change
                count = n
                Fmin  = f
            end
            if count < n                            # making progress
                Fmin       = f
                g          = fmingr(b)
                gradcount += 1
                iter      += 1
                D1 = 0.0
                for i in 1:n
                    t[i] = steplength * t[i]
                    c[i] = g[i] - c[i]
                    D1  += t[i] * c[i]
                end
                if D1 > 0
                    D2 = 0.0
                    for i in 1:n
                        s = 0.0
                        for j in 1:i;   s += B[i, j] * c[j]; end
                        for j in i+1:n; s += B[j, i] * c[j]; end
                        X[i] = s
                        D2  += s * c[i]
                    end
                    D2 = 1.0 + D2 / D1
                    for i in 1:n, j in 1:i
                        B[i, j] += (D2 * t[i] * t[j] - X[i] * t[j] -
                                    t[i] * X[j]) / D1
                    end
                else                                # D1 < 0
                    ilast = gradcount
                end
            else                                    # no progress
                if ilast < gradcount
                    count = 0
                    ilast = gradcount
                end
            end
        else                                        # uphill search
            count = 0
            ilast == gradcount ? (count = n) : (ilast = gradcount)
        end
        iter >= maxit && break
        gradcount - ilast > 2 * n && (ilast = gradcount)   # periodic restart
        (count == n && ilast == gradcount) && break
    end
    b, Fmin, iter < maxit ? 0 : 1, funcount, gradcount
end

"""
    nmmin(Bvec, fminfn; maxit = 500, abstol = -Inf, intol = √eps,
          alpha = 1.0, bet = 0.5, gamm = 2.0)

Nelder-Mead simplex minimizer of R. Returns `(X, Fmin, fail, fncount)`.
"""
function nmmin(B0::AbstractVector, fminfn; maxit::Int = 500,
               abstol::Real = -Inf, intol::Real = _RELTOL, alpha::Real = 1.0,
               bet::Real = 0.5, gamm::Real = 2.0)
    Bvec = Float64.(collect(B0))
    n    = length(Bvec)
    maxit <= 0 && return Bvec, fminfn(Bvec), 0, 0
    P    = zeros(n + 1, n + 2)
    fail = 0
    f    = fminfn(Bvec)
    isfinite(f) || throw(DomainError(f,
        "function cannot be evaluated at initial parameters"))
    funcount = 1
    convtol  = intol * (abs(f) + intol)
    n1, C    = n + 1, n + 2
    P[n1, 1] = f
    P[1:n, 1] .= Bvec
    L    = 1
    size = 0.0
    step = 0.0
    for i in 1:n
        0.1 * abs(Bvec[i]) > step && (step = 0.1 * abs(Bvec[i]))
    end
    step == 0.0 && (step = 0.1)
    for j in 2:n1
        P[1:n, j] .= Bvec
        trystep = step
        while P[j - 1, j] == Bvec[j - 1]
            P[j - 1, j] = Bvec[j - 1] + trystep
            trystep *= 10
        end
        size += trystep
    end
    oldsize  = size
    calcvert = true
    while true
        if calcvert
            for j in 1:n1
                if j != L
                    Bvec .= P[1:n, j]
                    f = fminfn(Bvec)
                    isfinite(f) || (f = _BIG)
                    funcount += 1
                    P[n1, j] = f
                end
            end
            calcvert = false
        end
        VL = P[n1, L]; VH = VL; H = L
        for j in 1:n1
            if j != L
                f = P[n1, j]
                if f < VL
                    L = j
                    VL = f
                end
                if f > VH
                    H = j
                    VH = f
                end
            end
        end
        (VH <= VL + convtol || VL <= abstol) && break
        for i in 1:n
            temp = -P[i, H]
            for j in 1:n1; temp += P[i, j]; end
            P[i, C] = temp / n
        end
        for i in 1:n
            Bvec[i] = (1.0 + alpha) * P[i, C] - alpha * P[i, H]
        end
        f = fminfn(Bvec); isfinite(f) || (f = _BIG); funcount += 1
        VR = f
        if VR < VL
            P[n1, C] = f
            for i in 1:n
                f       = gamm * Bvec[i] + (1 - gamm) * P[i, C]
                P[i, C] = Bvec[i]
                Bvec[i] = f
            end
            f = fminfn(Bvec); isfinite(f) || (f = _BIG); funcount += 1
            if f < VR
                P[1:n, H] .= Bvec; P[n1, H] = f
            else
                P[1:n, H] .= P[1:n, C]; P[n1, H] = VR
            end
        else
            if VR < VH
                P[1:n, H] .= Bvec; P[n1, H] = VR
            end
            for i in 1:n
                Bvec[i] = (1 - bet) * P[i, H] + bet * P[i, C]
            end
            f = fminfn(Bvec); isfinite(f) || (f = _BIG); funcount += 1
            if f < P[n1, H]
                P[1:n, H] .= Bvec; P[n1, H] = f
            elseif VR >= VH                         # shrink
                calcvert = true
                size     = 0.0
                for j in 1:n1
                    if j != L
                        for i in 1:n
                            P[i, j] = bet * (P[i, j] - P[i, L]) + P[i, L]
                            size   += abs(P[i, j] - P[i, L])
                        end
                    end
                end
                if size < oldsize
                    oldsize = size
                else
                    fail = 10
                    break
                end
            end
        end
        funcount > maxit && break
    end
    X = P[1:n, L]
    funcount > maxit && (fail = 1)
    X, P[n1, L], fail, funcount
end

"""
    optimhess(par, fn; parscale = ones, ndeps = 1e-3)

Numerical Hessian of R's optimhess(): central differences of the numerical
gradient, symmetrized.
"""
function optimhess(par::AbstractVector, fn;
                   parscale::AbstractVector = ones(length(par)),
                   ndeps::AbstractVector = fill(1e-3, length(par)))
    npar = length(par)
    ps   = Float64.(collect(parscale)); nd = Float64.(collect(ndeps))
    dpar = Float64.(collect(par)) ./ ps
    ans  = zeros(npar, npar)
    for i in 1:npar
        e        = nd[i] / ps[i]
        dpar[i] += e
        df1      = _numgrad(fn, dpar, ps, nd)
        dpar[i] -= 2e
        df2      = _numgrad(fn, dpar, ps, nd)
        for j in 1:npar
            ans[i, j] = (df1[j] - df2[j]) / (2 * e * ps[i] * ps[j])
        end
        dpar[i] += e
    end
    for i in 1:npar, j in 1:i-1
        tmp = 0.5 * (ans[i, j] + ans[j, i])
        ans[i, j] = ans[j, i] = tmp
    end
    ans
end

"""
    optim(par, fn; method = "BFGS", hessian = false, maxit = nothing,
          parscale = nothing, ndeps = nothing, reltol = √eps, abstol = -Inf)

R's optim() for the methods `"BFGS"` and `"Nelder-Mead"` with numerical
gradients. Returns a named tuple `(par, value, convergence, fncount,
grcount, hessian)`.
"""
function optim(par::AbstractVector, fn; method::AbstractString = "BFGS",
               hessian::Bool = false, maxit = nothing, parscale = nothing,
               ndeps = nothing, reltol::Real = _RELTOL, abstol::Real = -Inf)
    p0   = Float64.(collect(par))
    npar = length(p0)
    ps   = parscale === nothing ? ones(npar) : Float64.(collect(parscale))
    nd   = ndeps === nothing ? fill(1e-3, npar) : Float64.(collect(ndeps))
    fminfn(p) = Float64(fn(p .* ps))
    dpar = p0 ./ ps
    if method == "BFGS"
        fmingr(p) = _numgrad(fn, p, ps, nd)
        dpar, val, fail, fc, gc = vmmin(dpar, fminfn, fmingr;
            maxit = maxit === nothing ? 100 : maxit, abstol = abstol,
            reltol = reltol)
    elseif method == "Nelder-Mead"
        dpar, val, fail, fc = nmmin(dpar, fminfn;
            maxit = maxit === nothing ? 500 : maxit, abstol = abstol,
            intol = reltol)
        gc = nothing
    else
        throw(ArgumentError("method must be \"BFGS\" or \"Nelder-Mead\""))
    end
    sol = dpar .* ps
    H   = hessian ? optimhess(sol, fn; parscale = ps, ndeps = nd) : nothing
    (par = sol, value = val, convergence = fail, fncount = fc, grcount = gc,
     hessian = H)
end
