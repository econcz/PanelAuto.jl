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

# the safeguarded step of More and Thuente (1994)
function _dcstep(stx, fx, dx, sty, fy, dy, stp, fp, dp, brackt, lo, hi)
    sgnd = dp * copysign(1.0, dx)
    function cubic(fa, da, xa; clip = false)
        th = 3 * (fa - fp) / (stp - xa) + da + dp
        s  = max(abs(th), abs(da), abs(dp))
        g2 = (th / s)^2 - (da / s) * (dp / s)
        th, s * sqrt(clip ? max(0.0, g2) : g2)
    end
    if fp > fx
        th, g = cubic(fx, dx, stx)
        stp < stx && (g = -g)
        r    = (g - dx + th) / (g - dx + g + dp)
        stpc = stx + r * (stp - stx)
        stpq = stx + dx / ((fx - fp) / (stp - stx) + dx) / 2 * (stp - stx)
        stpf = abs(stpc - stx) < abs(stpq - stx) ? stpc : stpc + (stpq - stpc) / 2
        brackt = true
    elseif sgnd < 0
        th, g = cubic(fx, dx, stx)
        stp > stx && (g = -g)
        r    = (g - dp + th) / (g - dp + g + dx)
        stpc = stp + r * (stx - stp)
        stpq = stp + dp / (dp - dx) * (stx - stp)
        stpf = abs(stpc - stp) > abs(stpq - stp) ? stpc : stpq
        brackt = true
    elseif abs(dp) < abs(dx)
        th, g = cubic(fx, dx, stx; clip = true)
        stp > stx && (g = -g)
        r    = (g - dp + th) / (g + (dx - dp) + g)
        stpc = r < 0 && g != 0 ? stp + r * (stx - stp) : stp > stx ? hi : lo
        stpq = stp + dp / (dp - dx) * (stx - stp)
        if brackt
            stpf = abs(stpc - stp) < abs(stpq - stp) ? stpc : stpq
            lim  = stp + 0.66 * (sty - stp)
            stpf = stp > stx ? min(lim, stpf) : max(lim, stpf)
        else
            stpf = abs(stpc - stp) > abs(stpq - stp) ? stpc : stpq
            stpf = max(lo, min(hi, stpf))
        end
    elseif brackt
        th, g = cubic(fy, dy, sty)
        stp > sty && (g = -g)
        r    = (g - dp + th) / (g - dp + g + dy)
        stpf = stp + r * (sty - stp)
    else
        stpf = stp > stx ? hi : lo
    end
    if fp > fx
        sty, fy, dy = stp, fp, dp
    else
        sgnd < 0 && ((sty, fy, dy) = (stx, fx, dx))
        stx, fx, dx = stp, fp, dp
    end
    stx, fx, dx, sty, fy, dy, stpf, brackt
end

"""
    lbfgsb(b, fn, lower, upper; maxit = 100, factr = 1e7, ndeps = 1e-3)

`optim(method = "L-BFGS-B")` of R with finite bounds and numerical derivatives,
for a few parameters: the algorithm of Byrd, Lu, Nocedal and Zhu (1995, version
of 1996) with the matrix B in dense form, the generalized Cauchy point, the
subspace minimization and the line search of More and Thuente (1994). Returns
the parameters, the value and the code of convergence (0; 1: `maxit` reached;
52: abnormal end).
"""
function lbfgsb(b0::AbstractVector, fn, lower::AbstractVector, upper::AbstractVector;
                maxit::Int = 100, factr::Real = 1e7, ndeps::Real = 1e-3)
    x = clamp.(Float64.(b0), lower, upper)
    n = length(x)
    ε = eps(Float64)
    function value(p)
        f = Float64(fn(copy(p)))
        isfinite(f) || throw(PanelAutoError("L-BFGS-B needs finite values of 'fn'"))
        f
    end
    function grad(p)
        g = zeros(n)
        for i in 1:n
            q = copy(p); up = dn = Float64(ndeps)
            q[i] = p[i] + ndeps
            q[i] > upper[i] && (q[i] = upper[i]; up = q[i] - p[i])
            v1   = Float64(fn(copy(q)))
            q[i] = p[i] - ndeps
            q[i] < lower[i] && (q[i] = lower[i]; dn = p[i] - q[i])
            v2   = Float64(fn(copy(q)))
            g[i] = (v1 - v2) / (up + dn)
            isfinite(g[i]) || throw(PanelAutoError("non-finite finite-difference value"))
        end
        g
    end
    pgnorm(p, g) = maximum(abs(g[i] < 0 ? max(p[i] - upper[i], g[i]) :
                                          min(p[i] - lower[i], g[i])) for i in 1:n)
    # B from theta I and the last (at most five) pairs (s, y)
    function bmat(pairs)
        isempty(pairs) && return Matrix{Float64}(I, n, n)
        s, v = pairs[end]
        B    = Matrix{Float64}(I, n, n) .* (dot(v, v) / dot(s, v))
        for (s, v) in pairs
            Bs = B * s
            B  = B .- Bs * Bs' ./ dot(s, Bs) .+ v * v' ./ dot(s, v)
        end
        B
    end
    f = value(x); g = grad(x)
    pgnorm(x, g) <= 0 && return x, f, 0
    pairs, it = Tuple{Vector{Float64}, Vector{Float64}}[], 0
    while true
        # the generalized Cauchy point
        B    = bmat(pairs)
        d    = -g
        d[((x .<= lower) .& (d .<= 0)) .| ((x .>= upper) .& (d .>= 0))] .= 0.0
        free = d .!= 0
        z    = copy(x)
        brk  = sort([((d[i] > 0 ? upper[i] - x[i] : lower[i] - x[i]) / d[i], i)
                     for i in 1:n if d[i] != 0])
        f1   = -dot(d, d)
        f2   = dot(d, B * d)
        f2o  = f2
        told = 0.0
        done = isempty(brk)
        dtm  = done ? 0.0 : -f1 / f2
        for (k, (tj, i)) in enumerate(brk)
            dt = tj - told
            dtm < dt && break
            z       = z .+ dt .* d
            z[i]    = d[i] > 0 ? upper[i] : lower[i]
            d[i]    = 0.0
            free[i] = false
            told    = tj
            k == length(brk) && (done = true; break)
            f1  = dot(g, d) + dot(z .- x, B * d)
            f2  = max(ε * f2o, dot(d, B * d))
            dtm = -f1 / f2
        end
        done || (z = z .+ max(dtm, 0.0) .* d)
        # a variable with a zero gradient stays free
        free .|= (g .== 0) .& (x .> lower) .& (x .< upper)
        # the subspace minimization, cut at the first bound
        if any(free) && !isempty(pairs)
            idx = findall(free)
            C   = cholesky(Symmetric(B[idx, idx]); check = false)
            issuccess(C) || (empty!(pairs); continue)
            dz  = B[idx, idx] \ -(g .+ B * (z .- x))[idx]
            a, ibd = 1.0, 0
            for (j, i) in enumerate(idx)
                dz[j] == 0 && continue
                room = (dz[j] < 0 ? lower[i] : upper[i]) - z[i]
                t    = room == 0 ? 0.0 : abs(dz[j] * a) > abs(room) ? room / dz[j] : a
                t < a && ((a, ibd) = (t, j))
            end
            for (j, i) in enumerate(idx)
                z[i] = j == ibd ? (dz[j] > 0 ? upper[i] : lower[i]) : z[i] + a * dz[j]
            end
        end
        # the line search
        d    = z .- x
        smax = 1.0
        if it > 0
            smax = 1e10
            for i in 1:n
                d[i] == 0 && continue
                room = (d[i] < 0 ? lower[i] : upper[i]) - x[i]
                if room == 0
                    smax = 0.0
                elseif abs(d[i] * smax) > abs(room)
                    smax = room / d[i]
                end
            end
        end
        x0, g0, f0 = copy(x), copy(g), f
        gd0 = dot(g, d)
        gd  = gd0
        stp = 1.0
        ok  = gd0 < 0 && stp <= smax
        if ok
            brackt, stage = false, 1
            gtest  = 1e-3 * gd0
            width  = smax
            width1 = 2 * width
            stx = sty = 0.0
            fx = fy = f0
            gx = gy = gd0
            smin, stop = 0.0, stp + 4 * stp
            nfun = 0
            while true
                nfun += 1
                nfun - 1 >= 20 && (ok = false; break)
                x  = stp == 1 ? copy(z) : stp .* d .+ x0
                f  = value(x)
                g  = grad(x)
                gd = dot(g, d)
                ftest = f0 + stp * gtest
                stage == 1 && f <= ftest && gd >= 0 && (stage = 2)
                ((brackt && (stp <= smin || stp >= stop)) ||
                 (brackt && stop - smin <= 0.1 * stop) ||
                 (stp == smax && f <= ftest && gd <= gtest) ||
                 (stp == 0 && (f > ftest || gd >= gtest)) ||
                 (f <= ftest && abs(gd) <= 0.9 * -gd0)) && break
                sh = stage == 1 && f <= fx && f > ftest ? gtest : 0.0
                stx, fx, gx, sty, fy, gy, stp, brackt =
                    _dcstep(stx, fx - stx * sh, gx - sh, sty, fy - sty * sh, gy - sh,
                            stp, f - stp * sh, gd - sh, brackt, smin, stop)
                fx, gx = fx + stx * sh, gx + sh
                fy, gy = fy + sty * sh, gy + sh
                if brackt
                    abs(sty - stx) >= 0.66 * width1 && (stp = stx + 0.5 * (sty - stx))
                    width1 = width
                    width  = abs(sty - stx)
                    smin, stop = min(stx, sty), max(stx, sty)
                else
                    smin = stp + 1.1 * (stp - stx)
                    stop = stp + 4 * (stp - stx)
                end
                stp = min(max(stp, 0.0), smax)
                brackt && (stp <= smin || stp >= stop || stop - smin <= 0.1 * stop) &&
                    (stp = stx)
            end
        end
        if !ok
            x, g, f = x0, g0, f0
            isempty(pairs) && return x, f, 52
            empty!(pairs)
            continue
        end
        it += 1
        it > maxit && return x, f, 1
        (pgnorm(x, g) <= 0 || f0 - f <= factr * ε * max(abs(f0), abs(f), 1.0)) &&
            return x, f, 0
        if (gd - gd0) * stp > ε * -gd0 * stp
            push!(pairs, (stp .* d, g .- g0))
            length(pairs) > 5 && popfirst!(pairs)
        end
    end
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
