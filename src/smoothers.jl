# Port of edgeR 5.0.0: R/maximizeInterpolant.R with src/interpolator.c and
# src/spline.f; R/locfitByCol.R with src/locfit_lite.c; R/loessByCol.R with
# src/loess_by_col.c; R/movingAverageByCol.R.
# Original authors: Aaron Lun (C++), Lizhong Chen (C), Gordon Smyth (R and
# locfit_lite.c, after Loader's locfit). locfitByCol last modified 30 Oct
# 2026; maximizeInterpolant 13 May 2024.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# maximizeInterpolant

# Forsythe, Malcolm and Moler cubic spline coefficients (edgeR's spline.f)
function fmm_spline!(b, c, d, x, y)
    n = length(x)
    nm1 = n - 1
    n < 2 && return
    if n < 3
        b[1] = (y[2] - y[1]) / (x[2] - x[1])
        c[1] = 0.0; d[1] = 0.0
        b[2] = b[1]; c[2] = 0.0; d[2] = 0.0
        return
    end
    d[1] = x[2] - x[1]
    c[2] = (y[2] - y[1]) / d[1]
    for i in 2:nm1
        d[i] = x[i+1] - x[i]
        b[i] = 2.0 * (d[i-1] + d[i])
        c[i+1] = (y[i+1] - y[i]) / d[i]
        c[i] = c[i+1] - c[i]
    end
    b[1] = -d[1]
    b[n] = -d[n-1]
    c[1] = 0.0
    c[n] = 0.0
    if n != 3
        c[1] = c[3] / (x[4] - x[2]) - c[2] / (x[3] - x[1])
        c[n] = c[n-1] / (x[n] - x[n-2]) - c[n-2] / (x[n-1] - x[n-3])
        c[1] = c[1] * d[1] * d[1] / (x[4] - x[1])
        c[n] = -c[n] * d[n-1] * d[n-1] / (x[n] - x[n-3])
    end
    for i in 2:n
        t = d[i-1] / b[i-1]
        b[i] = b[i] - t * d[i-1]
        c[i] = c[i] - t * c[i-1]
    end
    c[n] = c[n] / b[n]
    for ib in 1:nm1
        i = n - ib
        c[i] = (c[i] - d[i] * c[i+1]) / b[i]
    end
    b[n] = (y[n] - y[nm1]) / d[nm1] + d[nm1] * (c[nm1] + 2.0 * c[n])
    for i in 1:nm1
        b[i] = (y[i+1] - y[i]) / d[i] - d[i] * (c[i+1] + 2.0 * c[i])
        d[i] = (c[i+1] - c[i]) / d[i]
        c[i] = 3.0 * c[i]
    end
    c[n] = 3.0 * c[n]
    d[n] = d[n-1]
    return
end

# edgeR's find_max: the abscissa maximizing the interpolating spline
function find_max(x, y, b, c, d)
    npts = length(x)
    maxed = -1.0
    maxed_at = 0
    for i in 1:npts
        if maxed_at == 0 || y[i] > maxed
            maxed = y[i]
            maxed_at = i
        end
    end
    x_max = x[maxed_at]
    fmm_spline!(b, c, d, x, y)
    # segment on the left of the highest knot
    if maxed_at > 1
        ld = d[maxed_at-1]; lc = c[maxed_at-1]; lb = b[maxed_at-1]
        delta = lc * lc - 3 * ld * lb
        if delta >= 0
            numerator = -lc - sqrt(delta)
            chosen = ld != 0 ? numerator / (3 * ld) : -1.0
            if chosen > 0 && chosen < x[maxed_at] - x[maxed_at-1]
                temp = ((ld * chosen + lc) * chosen + lb) * chosen + y[maxed_at-1]
                if temp > maxed
                    maxed = temp
                    x_max = chosen + x[maxed_at-1]
                end
            end
        end
    end
    # and on the right
    if maxed_at < npts
        rd = d[maxed_at]; rc = c[maxed_at]; rb = b[maxed_at]
        delta = rc * rc - 3 * rd * rb
        if delta >= 0
            numerator = -rc - sqrt(delta)
            chosen = rd != 0 ? numerator / (3 * rd) : -1.0
            if chosen > 0 && chosen < x[maxed_at+1] - x[maxed_at]
                temp = ((rd * chosen + rc) * chosen + rb) * chosen + y[maxed_at]
                if temp > maxed
                    maxed = temp
                    x_max = chosen + x[maxed_at]
                end
            end
        end
    end
    return x_max
end

"""
    maximizeInterpolant(x, y)

For each row of `y` (values at the sorted, distinct points `x`), the point
where the interpolating cubic spline is largest. Used to find maximum
likelihood dispersions from likelihoods computed on a grid.
"""
function maximizeInterpolant(x::AbstractVector{<:Real}, y::AbstractVecOrMat{<:Real})
    if y isa AbstractVector
        @warn "coverting vector of likelihoods to matrix format for interpolation"
        y = reshape(y, 1, :)
    end
    length(x) == size(y, 2) || throw(DimensionMismatch("number of columns must equal number of spline points"))
    (issorted(x) && allunique(x)) || throw(ArgumentError("spline points must be unique and sorted"))
    xs = Float64.(x)
    n = length(xs)
    b, c, d, row = zeros(n), zeros(n), zeros(n), zeros(n)
    return [find_max(xs, getrow!(row, y, i), b, c, d) for i in axes(y, 1)]
end

# ---------------------------------------------------------------------------
# locfitByCol (locfit_lite.c)

const LOCFIT_CUT = 0.8

_tricube(d, h) = h == 0 ? Float64(d == 0) : (u = d / h; u >= 1 ? 0.0 : (v = 1 - u * u * u; v * v * v))

# Bandwidth at t: distance to the k-th nearest point; also the 0-based run
# lo .. lo + len - 1 of points with positive weight
function _bandwidth(xs, n, k, t)
    h = 0.0
    if k >= n
        h = max(t - xs[1], xs[n] - t) * (k / n)
        l = 0
        r = n - 1
    else
        a = 0
        b = n
        while a < b
            j = (a + b) ÷ 2
            xs[j+1] < t ? (a = j + 1) : (b = j)
        end
        l = a - 1
        r = a
        j = 0
        while j < k
            if l >= 0 && (r >= n || t - xs[l+1] <= xs[r+1] - t)
                h = t - xs[l+1]
                l -= 1
            else
                h = xs[r+1] - t
                r += 1
            end
            j += 1
        end
        l += 1
        r -= 1
        while l > 0 && _tricube(t - xs[l], h) > 0
            l -= 1
        end
        while r < n - 1 && _tricube(xs[r+2] - t, h) > 0
            r += 1
        end
    end
    while l <= r && _tricube(abs(xs[l+1] - t), h) == 0
        l += 1
    end
    while r >= l && _tricube(abs(xs[r+1] - t), h) == 0
        r -= 1
    end
    return h, l, r - l + 1
end

# Equivalent kernel of the local fit at t: value row, then slope row (deg > 0).
# Returns (status, ker): 1 ok, 0 no weight, -1 eigen failure.
function _local_kernel(xs, ws, t, h, deg)
    m = length(xs)
    p = deg + 1
    nc = (deg > 0) + 1
    Z = zeros(p, p)
    W = zeros(m)
    pw = zeros(p)
    s0 = 0.0
    for i in 1:m
        W[i] = _tricube(abs(xs[i] - t), h) * ws[i]
        s0 += W[i]
        pw[1] = 1.0
        for a in 2:p
            pw[a] = pw[a-1] * (xs[i] - t)
        end
        for a in 1:p, b in 1:p
            Z[a, b] += W[i] * pw[a] * pw[b]
        end
    end
    s0 == 0 && return (0, Float64[])
    D = [Z[a, a] > 0 ? 1 / sqrt(Z[a, a]) : 0.0 for a in 1:p]
    S = [D[a] * Z[a, b] * D[b] for a in 1:p, b in 1:p]
    ev, Q = try
        LAPACK.syev!('V', 'U', S)
    catch
        return (-1, Float64[])
    end
    tol = 1e-8 * ev[p]
    M = zeros(p, p)
    for a in 1:p, b in 1:p
        sum = 0.0
        for j in 1:p
            ev[j] > tol && (sum += Q[a, j] * Q[b, j] / ev[j])
        end
        M[a, b] = D[a] * D[b] * sum
    end
    c = zeros(nc)
    for a in 1:nc
        c[a] = a == 1 ? 1.0 : 0.0
        for b in 1:p
            c[a] -= M[a, b] * Z[b, 1]
        end
        c[a] /= s0
    end
    ker = zeros(m * nc)
    for i in 1:m
        pw[1] = 1.0
        for a in 2:p
            pw[a] = pw[a-1] * (xs[i] - t)
        end
        for a in 1:nc
            sum = c[a]
            for b in 1:p
                sum += M[a, b] * pw[b]
            end
            ker[(a-1)*m+i] = W[i] * sum
        end
    end
    return (1, ker)
end

struct LocfitSmoother
    n::Int
    deg::Int
    ord::Vector{Int}       # xs[i] = x[ord[i]]
    xs::Vector{Float64}
    vx::Vector{Float64}    # vertices (0-based ids map to index id + 1)
    pa::Vector{Int}
    pb::Vector{Int}
    lo::Vector{Int}
    len::Vector{Int}
    ker::Vector{Vector{Float64}}
    leaf::Vector{Tuple{Int,Int}}
    nfill::Int
end

function locfit_setup(x::Vector{Float64}, w::Vector{Float64}, alpha::Float64, deg::Int)
    n = length(x)
    a0 = alpha > 1 ? 1.0 : 1 / alpha
    nvm = trunc(Int, (5 * a0 / LOCFIT_CUT + 1) * 2)
    k = floor(n * alpha + 1e-12)
    xs = copy(x)
    ord = collect(1:n)
    rsort_with_index!(xs, ord)
    ws = w[ord]

    vx = Float64[]; vh = Float64[]; pa = Int[]; pb = Int[]; lo = Int[]; len = Int[]; pseudo = Bool[]
    for v in 0:1
        t = v == 0 ? xs[1] : xs[n]
        h, l, m = _bandwidth(xs, n, k, t)
        push!(vx, t); push!(vh, h); push!(pa, -1); push!(pb, -1); push!(lo, l); push!(len, m); push!(pseudo, false)
    end
    leaf = Tuple{Int,Int}[]
    stack = Int[]
    a, b = 0, 1
    while true
        le = vx[b+1] - vx[a+1]
        hmin = min(vh[a+1], vh[b+1])
        hmin <= 0 && (hmin = max(vh[a+1], vh[b+1]))
        score = hmin > 0 ? le / hmin : 2 * le / (vx[2] - vx[1])
        if score > LOCFIT_CUT
            length(vx) == nvm && throw(ErrorException("locfitByCol: too many vertices in the adaptive tree"))
            v = length(vx)
            t = (vx[a+1] + vx[b+1]) / 2
            ps = le < LOCFIT_CUT * min(vh[a+1], vh[b+1])
            if ps
                h, l, m = (vh[a+1] + vh[b+1]) / 2, 0, 0
            else
                h, l, m = _bandwidth(xs, n, k, t)
            end
            push!(vx, t); push!(vh, h); push!(pa, a); push!(pb, b); push!(lo, l); push!(len, m); push!(pseudo, ps)
            push!(stack, v, b)
            b = v
            continue
        end
        push!(leaf, (a, b))
        isempty(stack) && break
        b = pop!(stack)
        a = pop!(stack)
    end

    ker = [Float64[] for _ in vx]
    nfill = 0
    for v in 0:length(vx)-1
        pseudo[v+1] && continue
        fit = 0
        if len[v+1] > 0
            r = lo[v+1]+1:lo[v+1]+len[v+1]
            fit, ker[v+1] = _local_kernel(view(xs, r), view(ws, r), vx[v+1], vh[v+1], deg)
        end
        if fit == -1
            throw(ErrorException("locfitByCol: eigen decomposition failed"))
        elseif fit == 0 && v < 2
            throw(ErrorException("locfitByCol: a local window has no positive weights"))
        elseif fit == 0
            len[v+1] = 0
            nfill += 1
        end
    end
    return LocfitSmoother(n, deg, ord, xs, vx, pa, pb, lo, len, ker, leaf, nfill)
end

function locfit_column!(y::AbstractVector{Float64}, s::LocfitSmoother)
    n, deg = s.n, s.deg
    ys = y[s.ord]
    nv = length(s.vx)
    f = zeros(nv)
    df = zeros(nv)
    for v in 1:nv
        m = s.len[v]
        if m > 0
            kp = s.ker[v]
            off = s.lo[v]
            sum = 0.0
            for i in 1:m
                sum += kp[i] * ys[off+i]
            end
            f[v] = sum
            if deg > 0
                sum = 0.0
                for i in 1:m
                    sum += kp[m+i] * ys[off+i]
                end
                df[v] = sum
            end
        else
            a = s.pa[v] + 1
            b = s.pb[v] + 1
            d = s.vx[b] - s.vx[a]
            f[v] = (f[a] + f[b]) / 2
            if deg > 0
                f[v] += d * (df[a] - df[b]) / 8
                df[v] = 1.5 * (f[b] - f[a]) / d - (df[a] + df[b]) / 4
            end
        end
    end
    j = 1
    nleaf = length(s.leaf)
    for i in 1:n
        while j < nleaf && s.xs[i] >= s.vx[s.leaf[j][2]+1]
            j += 1
        end
        a = s.leaf[j][1] + 1
        b = s.leaf[j][2] + 1
        d = s.vx[b] - s.vx[a]
        if d == 0
            sum = f[a]
        else
            u = (s.xs[i] - s.vx[a]) / d
            if deg == 0
                sum = (1 - u) * f[a] + u * f[b]
            else
                h1 = u * u * (3 - 2 * u)
                sum = (1 - h1) * f[a] + h1 * f[b] + d * u * (1 - u) * ((1 - u) * df[a] - u * df[b])
            end
        end
        y[s.ord[i]] = sum
    end
    return y
end

"""
    locfitByCol(y, x=nothing; weights=1, span=0.5, degree=0)

Smooth each column of `y` against `x` by local regression (locfit's
default: tricube kernel, nearest-neighbour bandwidth `span`, fitted at the
vertices of an adaptive tree and interpolated), as edgeR's `locfitByCol`.
"""
function locfitByCol(y::AbstractMatrix{<:Real}, x=nothing; weights=1, span::Real=0.5, degree::Integer=0)
    ntags = size(y, 1)
    w = weights isa Real ? fill(Float64(weights), ntags) : Float64.(weights)[mod1.(1:ntags, length(weights))]
    xv = x === nothing ? collect(1.0:ntags) : Float64.(x)
    degree in 0:3 || throw(ArgumentError("degree must be 0, 1, 2 or 3"))
    out = Matrix{Float64}(y)
    (span * ntags < 2 || ntags <= 1 || size(y, 2) == 0) && return out
    (all(isfinite, out) && all(isfinite, xv) && all(isfinite, w)) || throw(ArgumentError("x, y and weights must be finite"))
    s = locfit_setup(xv, w, Float64(span), Int(degree))
    for j in axes(out, 2)
        locfit_column!(view(out, :, j), s)
    end
    s.nfill > 0 && @warn "locfitByCol: $(s.nfill) local fits had no points with positive weight and were interpolated"
    return out
end

# ---------------------------------------------------------------------------
# loessByCol (loess_by_col.c)

"""
    loessByCol(y, x=nothing; span=0.5)

Locally weighted mean (degree-0 loess, tricube weights) of each column of
`y` against `x`, as edgeR's `loessByCol`. Returns
`(fitted_values, leverages)`.
"""
function loessByCol(y::AbstractMatrix{<:Real}, x=nothing; span::Real=0.5)
    ntags, ncols = size(y)
    xv = x === nothing ? collect(1.0:ntags) : Float64.(x)
    length(xv) == ntags || throw(DimensionMismatch("Length of `x` must match row dimension of 'y'"))
    nspan = min(floor(Int, span * ntags), ntags)
    nspan <= 1 && return (fitted_values=Matrix{Float64}(y), leverages=ones(ntags))

    low_value = 1e-10
    xs = copy(xv)
    ind = collect(1:ntags)
    rsort_with_index!(xs, ind)
    yy = zeros(ntags, ncols)
    lv = zeros(ntags)
    total = ntags
    frame_end = nspan - 1          # 0-based
    for cur_p in 0:total-1
        cur_p > frame_end && (frame_end = cur_p)
        back_dist = xs[cur_p+1] - xs[frame_end-nspan+2]
        front_dist = xs[frame_end+1] - xs[cur_p+1]
        max_dist = max(back_dist, front_dist)
        while frame_end < total - 1 && cur_p + nspan - 1 > frame_end
            back_dist = xs[cur_p+1] - xs[frame_end-nspan+3]
            front_dist = xs[frame_end+2] - xs[cur_p+1]
            next_max = max(back_dist, front_dist)
            diff = (next_max - max_dist) / max_dist
            if diff > low_value
                break
            elseif diff < 0
                max_dist = next_max
            end
            frame_end += 1
        end
        total_weight = 0.0
        row = ind[cur_p+1]
        yy[row, :] .= 0.0
        for m in frame_end:-1:0
            rel_dist = max_dist > low_value ? abs(xs[cur_p+1] - xs[m+1]) / max_dist : 0.0
            u = 1.0 - rel_dist * rel_dist * rel_dist
            weight = u * u * u
            weight < 0 && continue
            total_weight += weight
            src = ind[m+1]
            for i in 1:ncols
                yy[row, i] += weight * y[src, i]
            end
            m == cur_p && (lv[row] = weight)
        end
        lv[row] /= total_weight
        for i in 1:ncols
            yy[row, i] /= total_weight
        end
    end
    return (fitted_values=yy, leverages=lv)
end

"""
    movingAverageByCol(x; width=5, full_length=true)

Moving average of each column of `x` over `width` rows. With
`full_length`, the output has as many rows as `x`, the windows shrinking at
the ends.
"""
function movingAverageByCol(x::AbstractMatrix{<:Real}; width::Integer=5, full_length::Bool=true)
    X = Matrix{Float64}(x)
    width <= 1 && return X
    n, m = size(X)
    if width > n
        width = n
        @warn "reducing moving average width to nrow(x)"
    end
    if full_length
        half1 = cld(width, 2)
        half2 = fld(width, 2)
        X = vcat(zeros(half1, m), X, zeros(half2, m))
    else
        width == n && return reshape([rmean(view(X, :, j)) for j in 1:m], 1, m)
        X = vcat(zeros(1, m), X)
    end
    n2 = size(X, 1)
    C = reduce(hcat, [rcumsum(view(X, :, j)) for j in 1:m])
    C = reshape(C, n2, m)
    D = C[width+1:n2, :] .- C[1:n2-width, :]
    n3 = size(D, 1)
    w = fill(Float64(width), n3)
    if full_length
        half1 > 1 && (w[1:half1-1] .= width .- (half1-1:-1:1))
        w[n3-half2+1:n3] .= width .- (1:half2)
    end
    return D ./ w
end
