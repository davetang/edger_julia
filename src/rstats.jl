# Ports of base R, splines and limma internals that edgeR's dispersion
# estimation depends on, kept faithful so results match R closely:
#
# - R's rsort_with_index (src/main/sort.c), Brent_fmin and optimize
#   (src/library/stats/src/optimize.c), seq(from, to, length.out)
# - splines::splineDesign (spline_basis in splines.c) and splines::ns,
#   including predict() for points outside the boundary knots
# - lm.fit and lm.wfit (LINPACK dqrls: dqrdc2 + dqrsl)
# - statmod's logmdigamma; limma's trigammaInverse, chooseLowessSpan, loessFit and
#   weightedLowess (weighted_lowess.c)
# - R's lowess (clowess in src/library/stats/src/lowess.c)
#
# R is GPL (>= 2); limma is GPL (>= 2).
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# Sorting, sequences, optimization

"""
    rsort_with_index!(x, idx)

R's `rsort_with_index`: Shell sort of `x` (NaN last), permuting `idx`
alongside. Not stable, which matters for the order of tied values.
"""
function rsort_with_index!(x::AbstractVector{Float64}, idx::AbstractVector{Int})
    n = length(x)
    rcmp(a, b) = isnan(a) ? (isnan(b) ? 0 : 1) : isnan(b) ? -1 : a < b ? -1 : a > b ? 1 : 0
    h = 1
    while h <= n ÷ 9
        h = 3h + 1
    end
    while h > 0
        for i in h:n-1
            v = x[i+1]
            iv = idx[i+1]
            j = i
            while j >= h && rcmp(x[j-h+1], v) > 0
                x[j+1] = x[j-h+1]
                idx[j+1] = idx[j-h+1]
                j -= h
            end
            x[j+1] = v
            idx[j+1] = iv
        end
        h ÷= 3
    end
    return x, idx
end

"""R's `seq(from, to, length.out = n)`: `from + i * by`, ending exactly at `to`."""
function rseq(from::Real, to::Real, n::Integer)
    n == 1 && return [Float64(from)]
    n == 2 && return Float64[from, to]
    from == to && return fill(Float64(from), n)
    n1 = n - 1
    by = (to - from) / n1
    return [Float64(from); [from + i * by for i in 1:n1-1]; Float64(to)]
end

"""
    brent_fmin(f, ax, bx, tol)

R's `Brent_fmin`: minimize `f` on `[ax, bx]` by golden section search and
parabolic interpolation, to tolerance `tol`. Returns the minimizer.
"""
function brent_fmin(f, ax::Real, bx::Real, tol::Real)
    c = (3.0 - sqrt(5.0)) * 0.5
    sqrteps = sqrt(eps(Float64))
    a = Float64(ax)
    b = Float64(bx)
    v = a + c * (b - a)
    w = v
    x = v
    d = 0.0
    e = 0.0
    fx = f(x)
    fv = fx
    fw = fx
    tol3 = tol / 3.0
    while true
        xm = (a + b) * 0.5
        tol1 = sqrteps * abs(x) + tol3
        t2 = tol1 * 2.0
        abs(x - xm) <= t2 - (b - a) * 0.5 && break
        p = 0.0
        q = 0.0
        r = 0.0
        if abs(e) > tol1    # fit parabola
            r = (x - w) * (fx - fv)
            q = (x - v) * (fx - fw)
            p = (x - v) * q - (x - w) * r
            q = (q - r) * 2.0
            q > 0.0 ? (p = -p) : (q = -q)
            r = e
            e = d
        end
        if abs(p) >= abs(q * 0.5 * r) || p <= q * (a - x) || p >= q * (b - x)
            # golden-section step
            e = x < xm ? b - x : a - x
            d = c * e
        else
            # parabolic-interpolation step
            d = p / q
            u = x + d
            if u - a < t2 || b - u < t2
                d = tol1
                x >= xm && (d = -d)
            end
        end
        u = abs(d) >= tol1 ? x + d : d > 0.0 ? x + tol1 : x - tol1
        fu = f(u)
        if fu <= fx
            u < x ? (b = x) : (a = x)
            v = w; w = x; x = u
            fv = fw; fw = fx; fx = fu
        else
            u < x ? (a = u) : (b = u)
            if fu <= fw || w == x
                v = w; fv = fw
                w = u; fw = fu
            elseif fu <= fv || v == x || v == w
                v = u; fv = fu
            end
        end
    end
    return x
end

"""
    roptimize(f, lower, upper; maximum=false, tol=eps()^0.25)

R's `optimize`: the location of the minimum (or maximum) of `f` on
`[lower, upper]`.
"""
roptimize(f, lower::Real, upper::Real; maximum::Bool=false, tol::Real=eps(Float64)^0.25) =
    maximum ? brent_fmin(x -> -f(x), lower, upper, tol) : brent_fmin(f, lower, upper, tol)

"""Cumulative sum accumulated like R's `cumsum` (long double in R)."""
function rcumsum(x)
    out = Vector{Float64}(undef, length(x))
    s = 0.0
    c = 0.0
    for (i, v) in enumerate(x)
        t = s + v
        c += abs(s) >= abs(v) ? (s - t) + v : (v - t) + s
        s = t
        out[i] = isfinite(s) ? s + c : s
    end
    return out
end

# ---------------------------------------------------------------------------
# B-splines and natural splines (R's splines package)

# set_cursor: (curs, boundary) with curs the 0-based index of the first knot > x
function _set_cursor(knots, ord, x)
    nk = length(knots)
    curs = -1
    boundary = false
    for i in 0:nk-1
        knots[i+1] >= x && (curs = i)
        knots[i+1] > x && break
    end
    if curs > nk - ord
        last_legit = nk - ord
        if x == knots[last_legit+1]
            boundary = true
            curs = last_legit
        end
    end
    return curs, boundary
end

function _diff_table!(rdel, ldel, knots, curs, x, ndiff)
    for i in 0:ndiff-1
        rdel[i+1] = knots[curs+i+1] - x
        ldel[i+1] = x - knots[curs-(i+1)+1]
    end
end

function _basis_funcs!(b, rdel, ldel, knots, curs, ordm1, x)
    _diff_table!(rdel, ldel, knots, curs, x, ordm1)
    b[1] = 1.0
    for j in 1:ordm1
        saved = 0.0
        for r in 0:j-1
            den = rdel[r+1] + ldel[j-1-r+1]
            if den != 0
                term = b[r+1] / den
                b[r+1] = saved + rdel[r+1] * term
                saved = ldel[j-1-r+1] * term
            else
                (r != 0 || rdel[r+1] != 0.0) && (b[r+1] = saved)
                saved = 0.0
            end
        end
        b[j+1] = saved
    end
end

function _evaluate!(a, rdel, ldel, knots, curs, boundary, ordm1, x, nder)
    boundary && nder == ordm1 && return 0.0
    outer = ordm1
    while nder > 0
        nder -= 1
        for k in 0:outer-1
            a[k+1] = outer * (a[k+2] - a[k+1]) / (knots[curs+k+1] - knots[curs-outer+k+1])
        end
        outer -= 1
    end
    _diff_table!(rdel, ldel, knots, curs, x, outer)
    while outer > 0
        outer -= 1
        for k in 0:outer
            a[k+1] = (a[k+2] * ldel[outer-k+1] + a[k+1] * rdel[k+1]) / (rdel[k+1] + ldel[outer-k+1])
        end
    end
    return a[1]
end

"""
    splineDesign(knots, x; ord=4, derivs=0)

The B-spline design matrix (R's `splines::splineDesign`) for `x` inside the
knot range: one row per `x`, one column per basis function; `derivs` (per
`x`, recycled) gives derivatives.
"""
function splineDesign(knots::AbstractVector{<:Real}, x::AbstractVector{<:Real}; ord::Integer=4, derivs=0)
    knots = sort(Float64.(knots))
    nk = length(knots)
    nx = length(x)
    ders = derivs isa Integer ? [derivs] : collect(Int, derivs)
    ncoef = nk - ord
    design = zeros(nx, ncoef)
    rdel = zeros(ord - 1)
    ldel = zeros(ord - 1)
    a = zeros(ord)
    vals = zeros(ord)
    for i in 1:nx
        xi = Float64(x[i])
        (xi < knots[ord] || knots[nk-ord+1] < xi) &&
            throw(DomainError(xi, "the x data must be in the range $(knots[ord]) to $(knots[nk-ord+1])"))
        curs, boundary = _set_cursor(knots, ord, xi)
        io = curs - ord
        der = ders[mod1(i, length(ders))]
        if io < 0 || io > nk
            vals .= NaN
        elseif der > 0
            der >= ord && throw(ArgumentError("derivs must be in 0:ord-1"))
            for ii in 1:ord
                fill!(a, 0.0)
                a[ii] = 1.0
                vals[ii] = _evaluate!(a, rdel, ldel, knots, curs, boundary, ord - 1, xi, der)
            end
        else
            _basis_funcs!(vals, rdel, ldel, knots, curs, ord - 1, xi)
        end
        for k in 1:ord
            design[i, io+k] = vals[k]
        end
    end
    return design
end

"""
    NaturalSpline

A natural cubic spline basis from [`ns`](@ref), keeping the knots so that
[`predict_ns`](@ref) can evaluate it at new points.
"""
struct NaturalSpline
    basis::Matrix{Float64}
    knots::Vector{Float64}
    boundary_knots::Vector{Float64}
    intercept::Bool
end

"""
    ns(x; df=nothing, knots=nothing, intercept=false, boundary_knots=nothing)

R's `splines::ns`: the natural cubic spline basis for `x`. Interior knots
are placed at quantiles of `x` when only `df` is given. Points outside the
boundary knots (only possible when they are given) get the linear
extrapolation R uses.
"""
function ns(x::AbstractVector{<:Real}; df=nothing, knots=nothing, intercept::Bool=false, boundary_knots=nothing)
    x = Float64.(x)
    given_boundary = boundary_knots !== nothing
    if given_boundary
        bk = sort(Float64.(collect(boundary_knots)))
        ol = x .< bk[1]
        or = x .> bk[2]
        outside = ol .| or
    else
        bk = length(x) == 1 ? x[1] .* [7, 9] ./ 8 : [minimum(x), maximum(x)]
        ol = or = outside = falses(length(x))
    end
    mk_knots = df !== nothing && knots === nothing
    if mk_knots
        nIknots = df - 1 - intercept
        if nIknots < 0
            nIknots = 0
            @warn "'df' was too small; have used $(1 + intercept)"
        end
        kn = nIknots > 0 ?
             [rquantile(x[.!outside], p) for p in rseq(0, 1, nIknots + 2)[2:end-1]] : Float64[]
    else
        kn = knots === nothing ? Float64[] : Float64.(collect(knots))
        all(isfinite, kn) || throw(ArgumentError("non-finite knots"))
        nIknots = length(kn)
    end
    if mk_knots && !isempty(kn)
        lrEq = (minimum(kn) in bk, maximum(kn) in bk)
        if lrEq[1]
            piv = bk[1]
            i = kn .== piv
            all(i) && throw(ArgumentError("all interior knots match left boundary knot"))
            kn[i] .+= (minimum(kn[kn .> piv]) - piv) / 8
        end
        if lrEq[2]
            piv = bk[2]
            i = kn .== piv
            all(i) && throw(ArgumentError("all interior knots match right boundary knot"))
            kn[i] .-= (piv - maximum(kn[kn .< piv])) / 8
        end
        any(lrEq) && @warn "shoving 'interior' knots matching boundary knots to inside"
    end
    Aknots = sort([fill(bk[1], 4); fill(bk[2], 4); kn])
    if any(outside)
        basis = zeros(length(x), nIknots + 4)
        for (side, pivot) in ((ol, bk[1]), (or, bk[2]))
            any(side) || continue
            tt = splineDesign(Aknots, [pivot, pivot]; ord=4, derivs=[0, 1])
            basis[side, :] = hcat(ones(count(side)), x[side] .- pivot) * tt
        end
        inside = .!outside
        any(inside) && (basis[inside, :] = splineDesign(Aknots, x[inside]; ord=4))
    else
        basis = splineDesign(Aknots, x; ord=4)
    end
    con = splineDesign(Aknots, bk; ord=4, derivs=[2, 2])
    if !intercept
        con = con[:, 2:end]
        basis = basis[:, 2:end]
    end
    qr_const = rqr(Matrix(con'))
    basis = Matrix(qr_qty(qr_const, Matrix(basis'))')[:, 3:end]
    return NaturalSpline(basis, kn, bk, intercept)
end

"""`predict(ns_basis, newx)` in R: the same natural spline basis at `newx`."""
predict_ns(s::NaturalSpline, newx::AbstractVector{<:Real}) =
    ns(newx; knots=s.knots, intercept=s.intercept, boundary_knots=s.boundary_knots).basis

# ---------------------------------------------------------------------------
# Least squares (lm.fit, lm.wfit) via LINPACK dqrls

# Apply the j-th Householder reflection stored in column j of `x` to `v`, as
# LINPACK's dqrsl does with BLAS ddot and daxpy, but in plain loops: BLAS
# kernels can round differently depending on where a vector sits in memory,
# and then genes with identical data would get slightly different results
# (breaking ties in rank-based tests such as camera(use_ranks = true))
function _householder!(v::AbstractVector{Float64}, x::AbstractMatrix{Float64}, j::Int, n::Int)
    (length(v) >= n && size(x, 1) >= n) || throw(DimensionMismatch("_householder!"))
    s = 0.0
    @inbounds for i in j:n
        s += x[i, j] * v[i]
    end
    t = -s / x[j, j]
    @inbounds for i in j:n
        v[i] += t * x[i, j]
    end
    return v
end

"""
    qr_qty(q::RQR, y)

R's `qr.qty`: multiply `y` by Q' (LINPACK `dqrsl`, job 1000, first `rank`
reflectors).
"""
function qr_qty(q::RQR, y::AbstractVecOrMat{<:Real})
    x = copy(q.qr)
    n = size(x, 1)
    size(y, 1) == n || throw(DimensionMismatch("y must have $n rows"))
    out = Matrix{Float64}(reshape(y, n, :))
    ju = min(q.rank, n - 1)
    for c in axes(out, 2)
        qty = view(out, :, c)
        for j in 1:ju
            q.qraux[j] == 0 && continue
            temp = x[j, j]
            x[j, j] = q.qraux[j]
            _householder!(qty, x, j, n)
            x[j, j] = temp
        end
    end
    return y isa AbstractVector ? vec(out) : out
end

"""
    lm_fit(X, y; tol=1e-7)

R's `lm.fit` for a single response: QR least squares (LINPACK `dqrls`).
Returns `coefficients` (NaN for aliased columns), `effects` (Q'y), `rank`,
`fitted_values` and `residuals`.
"""
function lm_fit(X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}; tol::Real=1e-7)
    n, p = size(X)
    q = rqr(X; tol)
    k = q.rank
    qty = qr_qty(q, y)
    # b: back-substitution with R (dqrsl, job 100)
    b = qty[1:k]
    for jj in 1:k
        j = k - jj + 1
        b[j] /= q.qr[j, j]
        j > 1 && BLAS.axpy!(j - 1, -b[j], view(q.qr, 1:j-1, j), 1, view(b, 1:j-1), 1)
    end
    # residuals: Q (0, qty[k+1:n]) (dqrsl, job 10)
    rsd = zeros(n)
    rsd[k+1:n] .= qty[k+1:n]
    x = copy(q.qr)
    for jj in 1:min(k, n - 1)
        j = min(k, n - 1) - jj + 1
        q.qraux[j] == 0 && continue
        temp = x[j, j]
        x[j, j] = q.qraux[j]
        t = -BLAS.dot(n - j + 1, view(x, j:n, j), 1, view(rsd, j:n), 1) / x[j, j]
        BLAS.axpy!(n - j + 1, t, view(x, j:n, j), 1, view(rsd, j:n), 1)
        x[j, j] = temp
    end
    coef = fill(NaN, p)
    coef[1:k] .= b
    coef[q.pivot] = copy(coef)
    return (coefficients=coef, effects=qty, rank=k, fitted_values=y .- rsd, residuals=rsd)
end

"""R's `lm.wfit` for positive weights: `lm.fit` on sqrt(w)-scaled data."""
function lm_wfit(X::AbstractMatrix{<:Real}, y::AbstractVector{<:Real}, w::AbstractVector{<:Real})
    wts = sqrt.(w)
    z = lm_fit(X .* wts, y .* wts)
    residuals = z.residuals ./ wts
    return (coefficients=z.coefficients, fitted_values=y .- residuals, residuals=residuals, rank=z.rank)
end

# ---------------------------------------------------------------------------
# limma helpers

"""statmod's `logmdigamma` (used by limma): log(x) - digamma(x), accurate for large x."""
function logmdigamma(z::Real)
    (isnan(z) || z <= 0) && return NaN
    if z < 5
        x = Float64(z)
        return log(x / (x + 5)) + logmdigamma(x + 5) + 1 / x + 1 / (x + 1) + 1 / (x + 2) + 1 / (x + 3) + 1 / (x + 4)
    end
    x = 1 / z^2
    tail = x * (-1 / 12 + x * (1 / 120 + x * (-1 / 252 + x * (1 / 240 + x * (-1 / 132 + x * (691 / 32760 + x * (-1 / 12 + (3617 * x) / 8160)))))))
    return 1 / (2 * z) - tail
end

"""
    trigammaInverse(x)

limma's `trigammaInverse`: solve trigamma(y) = x by Newton's method,
iterating on the whole vector as limma does.
"""
function trigammaInverse(x::AbstractVector{<:Real})
    y = Float64.(x)
    out = similar(y)
    rest = trues(length(y))
    for i in eachindex(y)
        if isnan(y[i])
            out[i] = y[i]; rest[i] = false
        elseif y[i] < 0
            out[i] = NaN; rest[i] = false
        elseif y[i] > 1e7
            out[i] = 1 / sqrt(y[i]); rest[i] = false
        elseif y[i] < 1e-6
            out[i] = 1 / y[i]; rest[i] = false
        end
    end
    any(rest) || return out
    xs = y[rest]
    z = 0.5 .+ 1 ./ xs
    iter = 0
    while true
        iter += 1
        tri = trigamma.(z)
        dif = tri .* (1 .- tri ./ xs) ./ polygamma.(2, z)
        z .+= dif
        maximum(-dif ./ z) < 1e-8 && break
        if iter > 50
            @warn "Iteration limit exceeded"
            break
        end
    end
    out[rest] = z
    return out
end
trigammaInverse(x::Real) = only(trigammaInverse([x]))

"""limma's `chooseLowessSpan`."""
chooseLowessSpan(n::Real; small_n::Real=50, min_span::Real=0.3, power::Real=1 / 3) =
    min(min_span + (1 - min_span) * (small_n / n)^power, 1.0)

# limma weighted_lowess.c: x sorted; returns fitted values (in x order)
function _weighted_lowess(x::Vector{Float64}, y::Vector{Float64}, w::Vector{Float64},
                          span::Float64, niter::Int, delta::Float64)
    THRESHOLD = 1e-7
    npts = length(x)
    totalweight = 0.0
    for pt in 1:npts
        totalweight += w[pt]
    end
    spanweight = totalweight * span
    subrange = (x[npts] - x[1]) / npts

    # seeds (0-based positions)
    seed = Int[0]
    last_pt = 0
    for pt in 1:npts-2
        if x[pt+1] - x[last_pt+1] > delta
            push!(seed, pt)
            last_pt = pt
        end
    end
    push!(seed, npts - 1)
    nseeds = length(seed)

    # window limits
    fstart = zeros(Int, nseeds); fend = zeros(Int, nseeds); fdist = zeros(nseeds)
    for curx in 1:nseeds
        curpt = seed[curx]
        left = right = curpt
        curw = w[curpt+1]
        ende = curpt == npts - 1
        ends = curpt == 0
        mdist = 0.0
        while curw < spanweight && (!ende || !ends)
            if ende
                left -= 1
                curw += w[left+1]
                left == 0 && (ends = true)
                ldist = x[curpt+1] - x[left+1]
                mdist < ldist && (mdist = ldist)
            elseif ends
                right += 1
                curw += w[right+1]
                right == npts - 1 && (ende = true)
                rdist = x[right+1] - x[curpt+1]
                mdist < rdist && (mdist = rdist)
            else
                ldist = x[curpt+1] - x[left]
                rdist = x[right+2] - x[curpt+1]
                if ldist < rdist
                    left -= 1
                    curw += w[left+1]
                    left == 0 && (ends = true)
                    mdist < ldist && (mdist = ldist)
                else
                    right += 1
                    curw += w[right+1]
                    right == npts - 1 && (ende = true)
                    mdist < rdist && (mdist = rdist)
                end
            end
        end
        while left > 0 && x[left+1] == x[left]
            left -= 1
        end
        while right < npts - 1 && x[right+1] == x[right+2]
            right += 1
        end
        fstart[curx] = left; fend[curx] = right; fdist[curx] = mdist
    end

    work = zeros(npts)
    robust = ones(npts)
    fitted = zeros(npts)
    function lowess_fit(curpt, left, right, dist)
        ymean = 0.0
        allweight = 0.0
        if dist < THRESHOLD
            for pt in left:right
                work[pt+1] = w[pt+1] * robust[pt+1]
                ymean += y[pt+1] * work[pt+1]
                allweight += work[pt+1]
            end
            return ymean / allweight
        end
        xmean = 0.0
        for pt in left:right
            work[pt+1] = (1 - (abs(x[curpt+1] - x[pt+1]) / dist)^3.0)^3.0 * w[pt+1] * robust[pt+1]
            xmean += work[pt+1] * x[pt+1]
            ymean += work[pt+1] * y[pt+1]
            allweight += work[pt+1]
        end
        xmean /= allweight
        ymean /= allweight
        var = 0.0
        covar = 0.0
        for pt in left:right
            temp = x[pt+1] - xmean
            var += temp * temp * work[pt+1]
            covar += temp * (y[pt+1] - ymean) * work[pt+1]
        end
        var < THRESHOLD && return ymean
        slope = covar / var
        intercept = ymean - slope * xmean
        return slope * x[curpt+1] + intercept
    end

    ror = zeros(Int, npts)
    for _ in 1:niter
        last_pt = 0
        fitted[1] = lowess_fit(0, fstart[1], fend[1], fdist[1])
        for cur_seed in 2:nseeds
            pt = seed[cur_seed]
            fitted[pt+1] = lowess_fit(pt, fstart[cur_seed], fend[cur_seed], fdist[cur_seed])
            if pt - last_pt > 1
                current = x[pt+1] - x[last_pt+1]
                if current > THRESHOLD * subrange
                    slope = (fitted[pt+1] - fitted[last_pt+1]) / current
                    intercept = fitted[pt+1] - slope * x[pt+1]
                    for subpt in last_pt+1:pt-1
                        fitted[subpt+1] = slope * x[subpt+1] + intercept
                    end
                else
                    endave = 0.5 * (fitted[pt+1] + fitted[last_pt+1])
                    for subpt in last_pt+1:pt-1
                        fitted[subpt+1] = endave
                    end
                end
            end
            last_pt = pt
        end
        # robustness weights
        resid_scale = 0.0
        for pt in 1:npts
            work[pt] = abs(y[pt] - fitted[pt])
            resid_scale += work[pt]
            ror[pt] = pt
        end
        resid_scale /= npts
        rsort_with_index!(work, ror)
        current = 0.0
        cmad = 0.0
        halfweight = totalweight / 2
        for pt in 1:npts
            current += w[ror[pt]]
            if current == halfweight
                cmad = 3 * (work[pt] + work[pt+1])
                break
            elseif current > halfweight
                cmad = 6 * work[pt]
                break
            end
        end
        cmad <= THRESHOLD * resid_scale && break
        for pt in 1:npts
            robust[ror[pt]] = work[pt] < cmad ? (1 - (work[pt] / cmad)^2.0)^2.0 : 0.0
        end
    end
    return fitted
end

"""
    weightedLowess(x, y, w; span=0.3, iterations=4, npts=200)

limma's `weightedLowess`: lowess with prior weights, fitted at up to `npts`
seed points and interpolated in between. Returns the fitted values.
"""
function weightedLowess(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, w::AbstractVector{<:Real};
                        span::Real=0.3, iterations::Integer=4, npts::Integer=200)
    o = r_order(Float64.(x))
    xs = Float64.(x[o])
    n = length(xs)
    delta = if npts >= n
        0.0
    else
        dx = sort(diff(xs))
        cumrange = rcumsum(dx)
        minimum(cumrange[length(dx)-k] / (npts - k) for k in 0:npts-1)
    end
    fit = _weighted_lowess(xs, Float64.(y[o]), Float64.(w[o]), Float64(span), Int(iterations), delta)
    out = similar(fit)
    out[o] = fit
    return out
end

# ---------------------------------------------------------------------------
# R's lowess: clowess in src/library/stats/src/lowess.c (R 4.6). edgeR
# carries the same algorithm as Fortran (src/lowess.f) for its QL dispersion
# trend.

function _lowest!(w, x, y, n, xs, nleft, nright, userw, rw)
    range = x[n] - x[1]
    h = max(xs - x[nleft], x[nright] - xs)
    h9 = 0.999 * h
    h1 = 0.001 * h
    a = 0.0
    j = nleft
    while j <= n
        w[j] = 0.0
        r = abs(x[j] - xs)
        if r <= h9
            if r <= h1
                w[j] = 1.0
            else
                q = r / h
                q = 1.0 - q * q * q
                w[j] = q * q * q
            end
            userw && (w[j] *= rw[j])
            a += w[j]
        elseif x[j] > xs
            break
        end
        j += 1
    end
    nrt = j - 1
    a <= 0 && return (0.0, false)
    for j in nleft:nrt
        w[j] /= a
    end
    if h > 0
        a = 0.0
        for j in nleft:nrt
            a += w[j] * x[j]
        end
        b = xs - a
        c = 0.0
        for j in nleft:nrt
            d = x[j] - a
            c += w[j] * (d * d)
        end
        if sqrt(c) > 0.001 * range
            b /= c
            for j in nleft:nrt
                w[j] *= (b * (x[j] - a) + 1.0)
            end
        end
    end
    ys = 0.0
    for j in nleft:nrt
        ys += w[j] * y[j]
    end
    return (ys, true)
end

"""
    clowess(x, y, f, nsteps, delta)

R's `clowess`: the lowess smooth of `y` against `x`, which must be sorted
increasingly. `nsteps` robustness iterations; points within `delta` of the
last fitted point are interpolated.
"""
function clowess(x::Vector{Float64}, y::Vector{Float64}, f::Real, nsteps::Integer, delta::Real)
    n = length(x)
    ys = zeros(n)
    n == 0 && return ys
    if n < 2
        ys[1] = y[1]
        return ys
    end
    rw = zeros(n)
    res = zeros(n)
    ns = max(min(trunc(Int, f * n + 1e-7), n), 2)
    iter = 1
    while iter <= nsteps + 1
        nleft, nright, last, i = 1, ns, 0, 1
        while true
            while nright < n
                d1 = x[i] - x[nleft]
                d2 = x[nright+1] - x[i]
                d1 <= d2 && break
                nleft += 1
                nright += 1
            end
            fit, ok = _lowest!(res, x, y, n, x[i], nleft, nright, iter > 1, rw)
            ys[i] = ok ? fit : y[i]
            if last < i - 1
                denom = x[i] - x[last]
                for j in last+1:i-1
                    alpha = (x[j] - x[last]) / denom
                    ys[j] = alpha * ys[i] + (1.0 - alpha) * ys[last]
                end
            end
            last = i
            cut = x[last] + delta
            i = last + 1
            while i <= n
                x[i] > cut && break
                if x[i] == x[last]
                    ys[i] = ys[last]
                    last = i
                end
                i += 1
            end
            i = max(last + 1, i - 1)
            last >= n && break
        end
        for i in 1:n
            res[i] = y[i] - ys[i]
        end
        sc = 0.0
        for i in 1:n
            sc += abs(res[i])
        end
        sc /= n
        iter > nsteps && break
        for i in 1:n
            rw[i] = abs(res[i])
        end
        m1 = n ÷ 2 + 1
        m2 = n - m1 + 1
        srt = sort(rw)
        cmad = 3.0 * (srt[m1] + srt[m2])
        cmad < 1e-7 * sc && break
        c9 = 0.999 * cmad
        c1 = 0.001 * cmad
        for i in 1:n
            r = abs(res[i])
            if r <= c1
                rw[i] = 1.0
            elseif r <= c9
                q = r / cmad
                q = 1.0 - q * q
                rw[i] = q * q
            else
                rw[i] = 0.0
            end
        end
        iter += 1
    end
    return ys
end

"""
    lowess(x, y; f=2/3, iter=3, delta=0.01 * (maximum(x) - minimum(x)))

R's `lowess`: returns `(x, y)` with `x` sorted (ties kept in their original
order) and `y` the smoothed values.
"""
function lowess(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; f::Real=2 / 3, iter::Integer=3, delta=nothing)
    length(x) == length(y) || throw(DimensionMismatch("x and y lengths differ"))
    o = r_order(Float64.(x))
    xs = Float64.(x[o])
    delta === nothing && (delta = isempty(xs) ? 0.0 : 0.01 * (xs[end] - xs[1]))
    iter < 0 && throw(ArgumentError("'iter' must be finite and >= 0"))
    (isfinite(delta) && delta >= 0) || throw(ArgumentError("'delta' must be finite and > 0"))
    return (x=xs, y=clowess(xs, Float64.(y[o]), f, iter, delta))
end

"""
    loessFit(y, x; weights=nothing, span=0.3, iterations=4, min_weight=1e-5, max_weight=1e5)

limma's `loessFit`: R's [`lowess`](@ref) without weights (or with equal
weights), otherwise its default `weightedLowess` method. Returns the fitted
values.
"""
function loessFit(y::AbstractVector{<:Real}, x::AbstractVector{<:Real}; weights=nothing, span::Real=0.3,
                  iterations::Integer=4, min_weight::Real=1e-5, max_weight::Real=1e5)
    n = length(y)
    length(x) == n || throw(DimensionMismatch("y and x have different lengths"))
    fitted = fill(NaN, n)
    obs = isfinite.(y) .& isfinite.(x)
    xobs = Float64.(x[obs])
    yobs = Float64.(y[obs])
    nobs = length(yobs)
    nobs == 0 && return fitted
    if span < 1 / nobs
        fitted[obs] = yobs
        return fitted
    end
    min_weight = max(min_weight, 0)
    if weights !== nothing
        length(weights) == n || throw(DimensionMismatch("y and weights have different lengths"))
        wobs = Float64.(weights[obs])
        wobs[isnan.(wobs)] .= 0
        wobs = min.(max.(wobs, min_weight), max_weight)
        maximum(wobs) - minimum(wobs) < 1e-15 && (weights = nothing)
    end
    if weights === nothing
        o = r_order(xobs)
        lo = lowess(xobs, yobs; f=span, iter=iterations - 1)
        fo = similar(yobs)
        fo[o] = lo.y
        fitted[obs] = fo
        return fitted
    end
    nwobs = min_weight > 0 ? nobs : count(>(0), wobs)
    if nwobs < 4 + 1 / span
        if nwobs == 1
            fitted[obs] .= yobs[wobs .> 0]
        else
            fitted[obs] = lm_wfit(hcat(ones(nobs), xobs), yobs, wobs).fitted_values
        end
        return fitted
    end
    fitted[obs] = weightedLowess(xobs, yobs, wobs; span, iterations, npts=200)
    return fitted
end

# ---------------------------------------------------------------------------
# R's optim(method = "Nelder-Mead") (nmmin in src/appl/optim.c) and cut()

"""
    nmmin(f, par; abstol=-Inf, reltol=sqrt(eps), alpha=1.0, beta=0.5, gamma=2.0, maxit=500)
        -> (par, value, counts, convergence)

R's Nelder-Mead minimizer (`optim(par, f)` with its defaults: no parameter
or function scaling). Non-finite function values count as 1e35.
"""
function nmmin(f, par::AbstractVector{<:Real}; abstol::Real=-Inf, reltol::Real=sqrt(eps(Float64)),
               alpha::Real=1.0, beta::Real=0.5, gamma::Real=2.0, maxit::Integer=500)
    big = 1.0e+35
    n = length(par)
    Bvec = Float64.(collect(par))
    if maxit <= 0
        return (par=Bvec, value=Float64(f(Bvec)), counts=0, convergence=0)
    end
    n1 = n + 1
    C = n + 2
    P = zeros(n1, n + 2)                 # P[i][j] in C: rows 1..n parameters, row n1 values
    fail = 0
    fv = Float64(f(Bvec))
    isfinite(fv) || throw(ArgumentError("function cannot be evaluated at initial parameters"))
    funcount = 1
    convtol = reltol * (abs(fv) + reltol)
    P[n1, 1] = fv
    for i in 1:n
        P[i, 1] = Bvec[i]
    end
    L = 1
    size = 0.0
    step = 0.0
    for i in 1:n
        0.1 * abs(Bvec[i]) > step && (step = 0.1 * abs(Bvec[i]))
    end
    step == 0.0 && (step = 0.1)
    for j in 2:n1
        for i in 1:n
            P[i, j] = Bvec[i]
        end
        trystep = step
        while P[j-1, j] == Bvec[j-1]
            P[j-1, j] = Bvec[j-1] + trystep
            trystep *= 10
        end
        size += trystep
    end
    oldsize = size
    calcvert = true
    while true
        if calcvert
            for j in 1:n1
                if j != L
                    for i in 1:n
                        Bvec[i] = P[i, j]
                    end
                    fv = Float64(f(Bvec))
                    isfinite(fv) || (fv = big)
                    funcount += 1
                    P[n1, j] = fv
                end
            end
            calcvert = false
        end
        VL = P[n1, L]
        VH = VL
        H = L
        for j in 1:n1
            if j != L
                fv = P[n1, j]
                if fv < VL
                    L = j
                    VL = fv
                end
                if fv > VH
                    H = j
                    VH = fv
                end
            end
        end
        (VH <= VL + convtol || VL <= abstol) && break
        for i in 1:n
            temp = -P[i, H]
            for j in 1:n1
                temp += P[i, j]
            end
            P[i, C] = temp / n
        end
        for i in 1:n
            Bvec[i] = (1.0 + alpha) * P[i, C] - alpha * P[i, H]
        end
        fv = Float64(f(Bvec))
        isfinite(fv) || (fv = big)
        funcount += 1
        VR = fv
        if VR < VL
            P[n1, C] = fv
            for i in 1:n
                fv = gamma * Bvec[i] + (1 - gamma) * P[i, C]
                P[i, C] = Bvec[i]
                Bvec[i] = fv
            end
            fv = Float64(f(Bvec))
            isfinite(fv) || (fv = big)
            funcount += 1
            if fv < VR
                for i in 1:n
                    P[i, H] = Bvec[i]
                end
                P[n1, H] = fv
            else
                for i in 1:n
                    P[i, H] = P[i, C]
                end
                P[n1, H] = VR
            end
        else
            if VR < VH
                for i in 1:n
                    P[i, H] = Bvec[i]
                end
                P[n1, H] = VR
            end
            for i in 1:n
                Bvec[i] = (1 - beta) * P[i, H] + beta * P[i, C]
            end
            fv = Float64(f(Bvec))
            isfinite(fv) || (fv = big)
            funcount += 1
            if fv < P[n1, H]
                for i in 1:n
                    P[i, H] = Bvec[i]
                end
                P[n1, H] = fv
            elseif VR >= VH
                calcvert = true
                size = 0.0
                for j in 1:n1
                    if j != L
                        for i in 1:n
                            P[i, j] = beta * (P[i, j] - P[i, L]) + P[i, L]
                            size += abs(P[i, j] - P[i, L])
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
        funcount <= maxit || break
    end
    funcount > maxit && (fail = 1)
    return (par=P[1:n, L], value=P[n1, L], counts=funcount, convergence=fail)
end

# R's .bincode(x, breaks, right, include.lowest): interval codes, 0 for none
function _bincode(x::AbstractVector{<:Real}, breaks::AbstractVector{Float64}; right::Bool=true,
                  include_lowest::Bool=false)
    nb1 = length(breaks) - 1
    lft = !right
    code = zeros(Int, length(x))
    for k in eachindex(x)
        xi = Float64(x[k])
        isnan(xi) && continue
        lo, hi = 0, nb1
        if xi < breaks[lo+1] || breaks[hi+1] < xi || (xi == breaks[(lft ? hi : lo)+1] && !include_lowest)
            continue
        end
        while hi - lo >= 2
            nw = (hi + lo) ÷ 2
            if xi > breaks[nw+1] || (lft && xi == breaks[nw+1])
                lo = nw
            else
                hi = nw
            end
        end
        code[k] = lo + 1
    end
    return code
end

"""
    rcut(x, breaks)

R's `cut(x, breaks, labels = FALSE)`: the interval codes of `x` (0 for
values outside, where R gives NA), with `breaks` a number of equal-width
intervals or the break points themselves (intervals closed on the right).
"""
function rcut(x::AbstractVector{<:Real}, breaks::Integer)
    breaks < 2 && throw(ArgumentError("invalid number of intervals"))
    nb = breaks + 1
    rx = extrema(x)
    dx = rx[2] - rx[1]
    if dx == 0
        dx = rx[1] != 0 ? abs(rx[1]) : 1.0
        br = rseq(rx[1] - dx / 1000, rx[2] + dx / 1000, nb)
    else
        br = rseq(rx[1], rx[2], nb)
        br[1] = rx[1] - dx / 1000
        br[nb] = rx[2] + dx / 1000
    end
    return _bincode(x, br)
end

function rcut(x::AbstractVector{<:Real}, breaks::AbstractVector{<:Real})
    br = sort(Float64.(breaks))
    allunique(br) || throw(ArgumentError("'breaks' are not unique"))
    return _bincode(x, br)
end
