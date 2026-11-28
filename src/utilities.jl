# Port of edgeR 5.0.0 utilities: R/goodTuring.R with src/good_turing.c,
# R/sumTechReps.R and R/thinCounts.R.
# Original authors: Gordon Smyth, Aaron Lun, Lizhong Chen, Yifang Hu.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# Simple Good-Turing frequency estimation

# edgeR's good_turing (Gale and Sampson's simple Good-Turing)
function _good_turing(obs::Vector{Int}, freq::Vector{Int}, conf::Float64)
    nrows = length(obs)
    bigN = 0.0
    XYs = meanX = meanY = Xsquares = 0.0
    log_obs = log.(Float64.(obs))
    last = nrows
    for i in 1:nrows
        bigN += obs[i] * freq[i]
        x = i == 1 ? 0 : obs[i-1]
        logO = log_obs[i]
        xx = i == last ? 2 * (obs[i] - x) : obs[i+1] - x
        logZ = log(2 * freq[i]) - log(xx)
        meanX += logO
        meanY += logZ
        XYs += logO * logZ
        Xsquares += logO * logO
    end
    meanX /= nrows
    meanY /= nrows
    XYs -= meanX * meanY * nrows
    Xsquares -= meanX * meanX * nrows
    slope = XYs / Xsquares
    pzero = (nrows == 0 || obs[1] != 1) ? 0.0 : freq[1] / bigN
    out = zeros(nrows)
    bigNprime = 0.0
    indiff = false
    for i in 1:nrows
        next_obs = obs[i] + 1
        y = next_obs * exp(slope * (log(next_obs) - log_obs[i]))
        (i == last || obs[i+1] != next_obs) && (indiff = true)
        if !indiff
            x = Float64(next_obs) * freq[i+1] / freq[i]
            if abs(x - y) <= conf * x * sqrt(1.0 / freq[i+1] + 1.0 / freq[i])
                indiff = true
            else
                out[i] = x
            end
        end
        indiff && (out[i] = y)
        bigNprime += out[i] * freq[i]
    end
    factor = (1.0 - pzero) / bigNprime
    out .*= factor
    return pzero, out
end

"""
    goodTuring(x; conf=1.96)

Simple Good-Turing frequency estimation (Gale and Sampson 1995) for a
vector of counts `x` (edgeR's `goodTuring`). Returns `(P0, proportion,
count, n, n0)`: the estimated total probability of unseen species, the
estimated proportion for each observed count, the distinct non-zero counts,
how many species have each count, and the number of zeros.
"""
function goodTuring(x::AbstractVector{<:Real}; conf::Real=1.96)
    xi = round.(Int, x)
    if maximum(xi) < length(xi)
        tab = [count(==(k), xi) for k in 0:maximum(xi)]
        n0 = tab[1]
        n = tab[2:end]
        r = collect(1:length(n))
        keep = n .> 0
        r, n = r[keep], n[keep]
    else
        r = sort(unique(xi))
        n = [count(==(v), xi) for v in r]
        if r[1] == 0
            n0 = n[1]
            n = n[2:end]
            r = r[2:end]
        else
            n0 = 0
        end
    end
    P0, prop = _good_turing(r, n, Float64(conf))
    return (P0=P0, proportion=prop, count=r, n=n, n0=n0)
end

"""
    goodTuringProportions(counts)

edgeR's `goodTuringProportions`: each library's counts replaced by their
simple Good-Turing proportions (zeros by the unseen probability shared
among the zero counts).
"""
function goodTuringProportions(counts::AbstractMatrix{<:Real})
    z = Matrix{Float64}(counts)
    for i in axes(z, 2)
        g = goodTuring(view(counts, :, i))
        p0 = g.P0 / g.n0
        for k in axes(z, 1)
            if z[k, i] == 0
                z[k, i] = p0
            else
                z[k, i] = g.proportion[findfirst(==(z[k, i]), g.count)]
            end
        end
    end
    return z
end

# ---------------------------------------------------------------------------
# Technical replicates

# Sums of the columns of x by ID, in order of first appearance
function _sum_by_id(x::AbstractMatrix, ID)
    ids = unique(ID)
    out = zeros(eltype(x) <: Integer ? eltype(x) : Float64, size(x, 1), length(ids))
    for (k, id) in enumerate(ids), j in findall(==(id), ID)
        out[:, k] .+= view(x, :, j)
    end
    return out, ids
end

"""
    sumTechReps(y::DGEList; ID=y.colnames)
    sumTechReps(x::AbstractMatrix, ID)

Sum technical replicates (edgeR's `sumTechReps`): columns with the same
`ID` are added together, in order of first appearance. For a `DGEList`,
library sizes are summed, normalization factors averaged geometrically,
offsets summed on the unlogged scale, prior offsets (`offset_prior`)
averaged, dispersions and weights removed, and
the sample names become the IDs. For a matrix, returns
`(counts, ids)`.
"""
function sumTechReps(x::AbstractMatrix{<:Real}, ID)
    length(ID) == size(x, 2) || throw(DimensionMismatch("ID must have one value per column"))
    return _sum_by_id(x, collect(ID))
end

function sumTechReps(y::DGEList; ID=y.colnames)
    ID = collect(ID)
    length(ID) == size(y, 2) || throw(DimensionMismatch("ID must have one value per column"))
    d = [k > 1 && ID[k] in ID[1:k-1] for k in eachindex(ID)]
    any(d) || return y
    x = copy(y)
    x.common_dispersion = x.trended_dispersion = x.tagwise_dispersion = nothing
    if x.weights !== nothing
        @warn "Removing weights, which are not currently handled by sumTechReps"
        x.weights = nothing
    end
    z = x[:, .!d]
    ids = unique(ID)
    n = [count(==(id), ID) for id in ids]
    z.counts, _ = _sum_by_id(y.counts, ID)
    z.samples.lib_size = vec(_sum_by_id(reshape(Float64.(y.samples.lib_size), 1, :), ID)[1])
    z.samples.norm_factors = exp.(vec(_sum_by_id(reshape(log.(y.samples.norm_factors), 1, :), ID)[1]) ./ n)
    if y.offset !== nothing
        z.offset = log.(_sum_by_id(exp.(y.offset), ID)[1])
        y.offset_prior === nothing || @warn "Object has both offset and offset_prior. Latter will be ignored."
    end
    # average the prior offsets of the replicates (edgeR does this even when
    # it says offset_prior will be ignored)
    y.offset_prior === nothing || (z.offset_prior = _sum_by_id(y.offset_prior, ID)[1] ./ n')
    z.colnames = string.(ids)
    z.pseudo_counts = nothing
    return z
end

# ---------------------------------------------------------------------------
# Thinning

# A binomial(n, p) variate: inversion for small n*p, Hörmann's BTRS otherwise
function _rbinom(rng, n::Integer, p::Real)
    (n <= 0 || p <= 0) && return 0
    p >= 1 && return Int(n)
    flip = p > 0.5
    pp = flip ? 1 - p : p
    k = if n * pp < 10
        q = 1 - pp
        s = pp / q
        a = (n + 1) * s
        r = q^n
        u = rand(rng)
        x = 0
        while u > r && x < n
            u -= r
            x += 1
            r *= (a / x - s)
        end
        x
    else
        spq = sqrt(n * pp * (1 - pp))
        b = 1.15 + 2.53 * spq
        a = -0.0873 + 0.0248 * b + 0.01 * pp
        c = n * pp + 0.5
        vr = 0.92 - 4.2 / b
        alpha = (2.83 + 5.1 / b) * spq
        lpq = log(pp / (1 - pp))
        m = floor((n + 1) * pp)
        h = loggamma(m + 1) + loggamma(n - m + 1)
        x = 0
        while true
            u = rand(rng) - 0.5
            v = rand(rng)
            us = 0.5 - abs(u)
            kk = floor((2 * a / us + b) * u + c)
            (kk < 0 || kk > n) && continue
            if us >= 0.07 && v <= vr
                x = Int(kk)
                break
            end
            v = log(v * alpha / (a / (us * us) + b))
            if v <= h - loggamma(kk + 1) - loggamma(n - kk + 1) + (kk - m) * lpq
                x = Int(kk)
                break
            end
        end
        x
    end
    return flip ? Int(n) - k : k
end

# A multinomial(size, prob) draw by sequential binomials, as R's rmultinom
function _rmultinom(rng, size::Integer, prob::AbstractVector{<:Real})
    K = length(prob)
    out = zeros(Int, K)
    p_tot = sum(prob)
    n = Int(size)
    for k in 1:K-1
        if prob[k] > 0
            pp = prob[k] / p_tot
            out[k] = pp < 1 ? _rbinom(rng, n, pp) : n
            n -= out[k]
        end
        n <= 0 && return out
        p_tot -= prob[k]
    end
    out[K] = n
    return out
end

"""
    thinCounts(x; prob=nothing, target_size=minimum(column sums), rng=Random.default_rng())

Random thinning of counts (edgeR's `thinCounts`): with `prob`, each read is
kept independently with that probability (binomial thinning); otherwise
reads are removed by multinomial sampling so each column sums to
`target_size` (a number or one per column). The random numbers come from
`rng`, so results differ from R's.
"""
function thinCounts(x::AbstractMatrix{<:Integer}; prob=nothing, target_size=nothing, rng=Random.default_rng())
    if prob !== nothing
        P = expand(prob, size(x)...; byrow=false)
        return [_rbinom(rng, x[i, j], P[i, j]) for i in axes(x, 1), j in axes(x, 2)]
    end
    x = Matrix{Int}(x)
    actual = vec(sum(x; dims=1))
    target_size === nothing && (target_size = minimum(actual))
    target = target_size isa Real ? fill(Int(target_size), size(x, 2)) : Int.(collect(target_size))
    any(target .> actual) && throw(ArgumentError("target_size bigger than actual size"))
    while true
        for j in axes(x, 2)
            diff = actual[j] - target[j]
            diff > 0 && (x[:, j] .-= _rmultinom(rng, diff, x[:, j]))
        end
        any(<(0), x) || return x
        x = max.(x, 0)
        actual = vec(sum(x; dims=1))
    end
end
