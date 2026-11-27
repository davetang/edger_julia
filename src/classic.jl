# Port of edgeR 5.0.0's classic pipeline: R/q2qnbinom.R, R/equalizeLibSizes.R,
# R/splitIntoGroups.R, R/condLogLikDerSize.R, R/condLogLikDerDelta.R,
# R/commonCondLogLikDerDelta.R, R/weightedCondLogLikDerDelta.R,
# R/estimateCommonDisp.R, R/estimateTagwiseDisp.R, R/maximizeQuadratic.R,
# R/binomTest.R, R/exactTest.R, R/exactTestDoubleTail.R,
# R/exactTestBetaApprox.R, R/exactTestBySmallP.R, R/exactTestByDeviance.R
# with src/exact_test_by_dev.c.
# Original authors: Mark Robinson, Davis McCarthy, Gordon Smyth, Yunshun
# Chen, Aaron Lun, Lizhong Chen.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# edgeR's dropEmptyLevels and the level order of a factor: a categorical
# keeps its (used) levels, anything else is sorted. Returns the level of
# each sample (1-based) and the level names.
function _group_codes(group, nlibs::Integer)
    group === nothing && return (ones(Int, nlibs), ["1"])
    length(group) == nlibs || throw(DimensionMismatch("Incorrect length of group."))
    g = droplevels!(categorical(collect(group)))
    return (Int.(levelcode.(g)), String.(string.(levels(g))))
end

# ---------------------------------------------------------------------------
# Quantile-to-quantile mapping and pseudo-counts

"""
    q2qnbinom(x, input_mean, output_mean; dispersion=0)

edgeR's `q2qnbinom`: map counts `x` from negative binomial distributions
with means `input_mean` to equivalent deviates of distributions with means
`output_mean` and the same dispersion, by averaging a normal and a gamma
approximation. `dispersion` is a scalar or one value per row.
"""
function q2qnbinom(x::AbstractMatrix{<:Real}, input_mean::AbstractMatrix{<:Real},
                   output_mean::AbstractMatrix{<:Real}; dispersion=0)
    minimum(x) < 0 && throw(ArgumentError("x must be non-negative"))
    minimum(input_mean) < 0 && throw(ArgumentError("input_mean must be non-negative"))
    minimum(output_mean) < 0 && throw(ArgumentError("output_mean must be non-negative"))
    minimum(dispersion) < 0 && throw(ArgumentError("dispersion must be non-negative"))
    nr, nc = size(x)
    d = expand(dispersion, nr, nc; byrow=false)
    out = Matrix{Float64}(undef, nr, nc)
    eps = 1e-14
    foreach_chunk(nr) do rows
        for j in 1:nc, i in rows
            xi = Float64(x[i, j])
            im = Float64(input_mean[i, j])
            om = Float64(output_mean[i, j])
            if im < eps || om < eps
                im += 0.25
                om += 0.25
            end
            ri = 1 + d[i, j] * im
            vi = im * ri
            ro = 1 + d[i, j] * om
            vo = om * ro
            upper = xi >= im
            p1 = rpnorm(xi; mean=im, sd=sqrt(vi), lower_tail=!upper, log_p=true)
            p2 = rpgamma(xi, im / ri, ri; lower_tail=!upper, log_p=true)
            q1 = rqnorm(p1; mean=om, sd=sqrt(vo), lower_tail=!upper, log_p=true)
            q2 = rqgamma(p2, om / ro, ro; lower_tail=!upper, log_p=true)
            out[i, j] = (q1 + q2) / 2
        end
    end
    return out
end

"""
    equalizeLibSizes(y::DGEList; dispersion=nothing)
    equalizeLibSizes(counts; group=nothing, dispersion=nothing, lib_size=nothing)

edgeR's `equalizeLibSizes`: pseudo-counts, the counts the libraries would
have had at a common library size (the geometric mean), by quantile
mapping (`q2qnbinom`) within each group. For a `DGEList` (dispersion
defaulting to its own) returns a copy with `pseudo_counts` and
`pseudo_lib_size` set; for a matrix, `(pseudo_counts, pseudo_lib_size)`.
"""
function equalizeLibSizes(y::DGEList; dispersion=nothing)
    dispersion === nothing && (dispersion = getDispersion(y))
    lib_size = y.samples.lib_size .* y.samples.norm_factors
    out = equalizeLibSizes(y.counts; group=y.samples.group, dispersion, lib_size)
    z = copy(y)
    z.pseudo_counts = out.pseudo_counts
    z.pseudo_lib_size = out.pseudo_lib_size
    return z
end

function equalizeLibSizes(y::AbstractMatrix{<:Real}; group=nothing, dispersion=nothing, lib_size=nothing)
    ntags, nlibs = size(y)
    codes, levs = _group_codes(group, nlibs)
    dispersion === nothing && (dispersion = 0.05)
    lib_size === nothing && (lib_size = colsums(y))
    length(lib_size) == nlibs || throw(DimensionMismatch("Incorrect length of lib_size."))
    lib_size = Float64.(lib_size)
    common_lib_size = exp(rmean(log.(lib_size)))
    input_mean = zeros(ntags, nlibs)
    output_mean = zeros(ntags, nlibs)
    for k in unique(codes)
        j = findall(==(k), codes)
        beta = mglmOneGroup(y[:, j]; dispersion, offset=log.(lib_size[j]))
        lambda = exp.(beta)
        for (c, jj) in enumerate(j)
            input_mean[:, jj] .= lambda .* lib_size[jj]
            output_mean[:, jj] .= lambda .* common_lib_size
        end
    end
    pseudo = q2qnbinom(y, input_mean, output_mean; dispersion)
    pseudo[pseudo .< 0] .= 0
    return (pseudo_counts=pseudo, pseudo_lib_size=common_lib_size)
end

"""
    splitIntoGroups(y::DGEList)
    splitIntoGroups(counts; group=nothing)

edgeR's `splitIntoGroups`: the columns of `counts` for each group, as a
vector of matrices in the order of the group levels.
"""
splitIntoGroups(y::DGEList) = splitIntoGroups(y.counts; group=y.samples.group)

function splitIntoGroups(y::AbstractMatrix{<:Real}; group=nothing)
    codes, levs = _group_codes(group, size(y, 2))
    return [Matrix{Float64}(y[:, codes .== k]) for k in eachindex(levs)]
end

# ---------------------------------------------------------------------------
# Conditional likelihoods

"""
    condLogLikDerSize(y, r; der=1)

edgeR's `condLogLikDerSize`: the conditional log-likelihood of each row of
`y` (one group of libraries of equal size) given its sum, as a function of
the size `r = 1/dispersion` (`der = 0`), or its first or second derivative.
"""
function condLogLikDerSize(y::AbstractVecOrMat{<:Real}, r; der::Integer=1)
    Y = y isa AbstractVector ? reshape(Float64.(y), 1, :) : Matrix{Float64}(y)
    ntags, n = size(Y)
    rv = r isa Real ? fill(Float64(r), ntags) : Float64.(r)
    der in (0, 1, 2) || throw(ArgumentError("der must be 0, 1 or 2"))
    out = zeros(ntags)
    foreach_chunk(ntags) do rows
        for i in rows
            m = rsum(view(Y, i, :)) / n
            ri = rv[i]
            if der == 0
                out[i] = rsum(rlgammafn(v + ri) for v in view(Y, i, :)) + rlgammafn(n * ri) - rlgammafn(n * (m + ri)) -
                         n * rlgammafn(ri)
            elseif der == 1
                out[i] = rsum(digamma(v + ri) for v in view(Y, i, :)) + n * digamma(n * ri) - n * digamma(n * (m + ri)) -
                         n * digamma(ri)
            else
                out[i] = rsum(trigamma(v + ri) for v in view(Y, i, :)) + n^2 * trigamma(n * ri) -
                         n^2 * trigamma(n * (m + ri)) - n * trigamma(ri)
            end
        end
    end
    return out
end

"""
    condLogLikDerDelta(y, delta; der=1)

edgeR's `condLogLikDerDelta`: [`condLogLikDerSize`](@ref) as a function of
`delta = dispersion / (1 + dispersion)`.
"""
function condLogLikDerDelta(y::AbstractVecOrMat{<:Real}, delta; der::Integer=1)
    r = delta isa Real ? (1 / delta) - 1 : (1 ./ delta) .- 1
    der == 0 && return condLogLikDerSize(y, r; der=0)
    der == 1 && return condLogLikDerSize(y, r; der=1) .* (-delta .^ (-2))
    der == 2 && return condLogLikDerSize(y, r; der=1) .* 2 .* (delta .^ (-3)) .+
                       condLogLikDerSize(y, r; der=2) .* (delta .^ (-4))
    throw(ArgumentError("der must be 0, 1 or 2"))
end

"""
    commonCondLogLikDerDelta(y, delta; der=0)

The conditional log-likelihood summed over genes and groups (`y` a vector
of matrices from [`splitIntoGroups`](@ref)), for `estimateCommonDisp`.
"""
function commonCondLogLikDerDelta(y::AbstractVector, delta; der::Integer=0)
    l0 = zeros(size(first(y), 1))
    for g in y
        l0 = condLogLikDerDelta(g, delta; der) .+ l0
    end
    return rsum(l0)
end

"""
    weightedCondLogLikDerDelta(y, delta, tag; prior_n=10, ntags=size(y[1], 1), der=0)

The conditional log-likelihood of gene `tag` plus `prior_n / ntags` times
the sum over all genes, for `estimateTagwiseDisp(method = "optimize")`.
"""
function weightedCondLogLikDerDelta(y::AbstractVector, delta, tag::Integer; prior_n=10, ntags=size(y[1], 1),
                                    der::Integer=0)
    l0 = zeros(ntags)
    for g in y
        l0 = condLogLikDerDelta(g, delta; der) .+ l0
    end
    m0 = rsum(l0)
    return l0[tag] + (prior_n / ntags) * m0
end

# ---------------------------------------------------------------------------
# Dispersion estimation

"""
    estimateCommonDisp(y::DGEList; tol=1e-6, rowsum_filter=5)
    estimateCommonDisp(counts; group=nothing, lib_size=nothing, tol=1e-6, rowsum_filter=5)

The common dispersion by maximizing the conditional likelihood of
pseudo-counts (quantile-adjusted conditional maximum likelihood, edgeR's
`estimateCommonDisp`). Genes with total count at most `rowsum_filter` are
left out. For a `DGEList`, returns a copy with `common_dispersion`, the
pseudo-counts and `AveLogCPM` set (`NaN` dispersion, with a warning, when
no group has replicates).
"""
function estimateCommonDisp(y::DGEList; tol::Real=1e-6, rowsum_filter::Real=5)
    out = copy(y)
    group = y.samples.group
    if all(<=(1), [count(==(l), group) for l in levels(group)])
        @warn "There is no replication, setting dispersion to NA."
        out.common_dispersion = NaN
        return out
    end
    lib_size = y.samples.lib_size .* y.samples.norm_factors
    d = estimateCommonDisp(y.counts; group, lib_size, tol, rowsum_filter)
    out.common_dispersion = d
    out = equalizeLibSizes(out; dispersion=d)
    out.AveLogCPM = aveLogCPM(out; dispersion=d)
    return out
end

function estimateCommonDisp(y::AbstractMatrix{<:Real}; group=nothing, lib_size=nothing, tol::Real=1e-6,
                            rowsum_filter::Real=5)
    ntags, nlibs = size(y)
    ntags == 0 && throw(ArgumentError("No data rows"))
    nlibs < 2 && throw(ArgumentError("Need at least two libraries"))
    group === nothing && (group = fill("1", nlibs))
    length(group) == nlibs || throw(DimensionMismatch("Incorrect length of group."))
    lib_size === nothing && (lib_size = colsums(y))
    length(lib_size) == nlibs || throw(DimensionMismatch("Incorrect length of lib_size."))
    sel = rowsums(y) .> rowsum_filter
    any(sel) || throw(ArgumentError("No genes satisfy rowsum filter"))
    disp = 0.01
    for _ in 1:2
        eq = equalizeLibSizes(y; group, dispersion=disp, lib_size)
        ysplit = splitIntoGroups(eq.pseudo_counts[sel, :]; group)
        delta = roptimize(d -> commonCondLogLikDerDelta(ysplit, d; der=0), 1e-4, 100 / (100 + 1);
                          maximum=true, tol)
        disp = delta / (1 - delta)
    end
    return disp
end

"""
    estimateTagwiseDisp(y::DGEList; prior_df=10, trend="movingave", span=nothing, method="grid",
                        grid_length=11, grid_range=(-6, 6), tol=1e-6)
    estimateTagwiseDisp(counts; group=nothing, lib_size=nothing, dispersion, AveLogCPM=nothing, <same keywords>)

Genewise dispersions by weighted conditional likelihood (edgeR's
`estimateTagwiseDisp`), squeezed towards the common dispersion (`trend =
"none"`) or towards an abundance trend (`"movingave"` or `"loess"`) with
`prior_df` prior degrees of freedom. `method = "grid"` interpolates the
likelihood on a grid of `grid_length` points `dispersion * 2^t`, `t` in
`grid_range`; `"optimize"` maximizes each gene's likelihood (no trend).
The `DGEList` method needs a common dispersion and returns a copy with
`tagwise_dispersion`, `prior_df`, `prior_n` and `span` set.
"""
function estimateTagwiseDisp(y::DGEList; prior_df::Real=10, trend="movingave", span=nothing, method="grid",
                             grid_length::Integer=11, grid_range=(-6, 6), tol::Real=1e-6)
    dispersion = y.common_dispersion
    dispersion === nothing && throw(ArgumentError("No common_dispersion found in the DGEList object. Run estimateCommonDisp first."))
    out = copy(y)
    out.AveLogCPM === nothing && (out.AveLogCPM = aveLogCPM(out))
    group = y.samples.group
    nlibs = size(y, 2)
    ngroups = length(unique(group))
    out.prior_df = Float64(prior_df)
    out.prior_n = prior_df / (nlibs - ngroups)
    span === nothing && (span = trend == "movingave" ? 0.3 : 0.5)
    lib_size = y.samples.lib_size .* y.samples.norm_factors
    out.tagwise_dispersion = estimateTagwiseDisp(y.counts; group, lib_size, dispersion, AveLogCPM=out.AveLogCPM,
                                                 prior_df, trend, span, method, grid_length, grid_range, tol)
    out.span = Float64(span)
    return out
end

function estimateTagwiseDisp(y::AbstractMatrix{<:Real}; group=nothing, lib_size=nothing, dispersion,
                             AveLogCPM=nothing, prior_df::Real=10, trend="movingave", span=nothing,
                             method="grid", grid_length::Integer=11, grid_range=(-6, 6), tol::Real=1e-6)
    ntags, nlibs = size(y)
    group === nothing && (group = fill("1", nlibs))
    length(group) == nlibs || throw(DimensionMismatch("Incorrect length of group."))
    lib_size === nothing && (lib_size = colsums(y))
    length(lib_size) == nlibs || throw(DimensionMismatch("Incorrect length of lib_size."))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(y; lib_size, dispersion))
    trend = String(trend)
    trend == "tricube" && (trend = "loess")
    trend in ("none", "loess", "movingave") || throw(ArgumentError("trend must be \"none\", \"loess\", \"movingave\" or \"tricube\""))
    method = String(method)
    method in ("grid", "optimize") || throw(ArgumentError("method must be \"grid\" or \"optimize\""))

    eq = equalizeLibSizes(y; group, dispersion, lib_size)
    u = splitIntoGroups(eq.pseudo_counts; group)
    ngroups = length(unique(group))
    prior_n = prior_df / (nlibs - ngroups)

    if method == "grid"
        spline_pts = rseq(grid_range[1], grid_range[2], grid_length)
        spline_disp = dispersion .* 2 .^ spline_pts
        grid_vals = spline_disp ./ (1 .+ spline_disp)
        l0 = zeros(ntags, grid_length)
        for j in 1:grid_length, g in u
            l0[:, j] = condLogLikDerDelta(g, grid_vals[j]; der=0) .+ l0[:, j]
        end
        span === nothing && (span = trend == "movingave" ? 0.3 : 0.5)
        m0 = if trend == "movingave"
            o = r_order(Float64.(AveLogCPM))
            oo = r_order(Float64.(o))
            movingAverageByCol(l0[o, :]; width=floor(Int, span * ntags))[oo, :]
        elseif trend == "loess"
            loessByCol(l0, AveLogCPM; span).fitted_values
        else
            repeat(reshape([rmean(view(l0, :, j)) for j in 1:grid_length], 1, :), ntags, 1)
        end
        l0a = l0 .+ prior_n .* m0
        d = maximizeInterpolant(spline_pts, l0a)
        return dispersion .* 2 .^ d
    end
    trend == "none" || throw(ArgumentError("optimize method doesn't allow for abundance-dispersion trend"))
    delta = zeros(ntags)
    for tag in 1:ntags
        delta[tag] = roptimize(d -> weightedCondLogLikDerDelta(u, d, tag; ntags, prior_n), 1e-4, 100 / (100 + 1);
                               maximum=true, tol)
    end
    return delta ./ (1 .- delta)
end

"""
    maximizeQuadratic(y, x=1:size(y, 2))

edgeR's `maximizeQuadratic`: for each row of `y`, the maximizer of the
parabola through the largest value and its two neighbours (the end point
if the largest value is at an end).
"""
function maximizeQuadratic(y::AbstractVecOrMat{<:Real}, x=1:size(y, 2))
    Y = y isa AbstractVector ? reshape(Float64.(y), 1, :) : Matrix{Float64}(y)
    ntags, npts = size(Y)
    Xm = x isa AbstractMatrix ? Matrix{Float64}(x) : repeat(reshape(Float64.(collect(x)), 1, :), ntags, 1)
    size(Xm) == size(Y) || throw(DimensionMismatch("The dimensions of x and y not matched."))
    z = fill(NaN, ntags)
    for g in 1:ntags
        i = argmax(view(Y, g, :))          # max.col: first maximum (ties broken at random in R)
        if i == 1
            z[g] = Xm[g, 1]
        elseif i == npts
            z[g] = Xm[g, npts]
        else
            y1, y2, y3 = Y[g, i-1], Y[g, i], Y[g, i+1]
            x1, x2, x3 = Xm[g, i-1], Xm[g, i], Xm[g, i+1]
            mid12 = (x1 + x2) / 2
            mid23 = (x2 + x3) / 2
            d21 = (y2 - y1) / (x2 - x1)
            d32 = (y3 - y2) / (x3 - x2)
            z[g] = (d21 * mid23 - d32 * mid12) / (d21 - d32)
        end
    end
    return z
end

# ---------------------------------------------------------------------------
# Exact tests

"""
    binomTest(y1, y2; n1=sum(y1), n2=sum(y2), p=n1/(n1+n2))

Exact binomial tests comparing counts `y1` and `y2` (edgeR's `binomTest`):
the rejection region is all values with lower probability than that
observed, as `binom.test`. Totals above 10,000 use a chi-square test with
continuity correction.
"""
function binomTest(y1::AbstractVector{<:Real}, y2::AbstractVector{<:Real}; n1=nothing, n2=nothing, p=nothing)
    length(y1) == length(y2) || throw(DimensionMismatch("y1 and y2 must have same length"))
    (any(isnan, y1) || any(isnan, y2)) && throw(ArgumentError("missing values not allowed"))
    y1 = round.(Float64.(y1))
    y2 = round.(Float64.(y2))
    (any(<(0), y1) || any(<(0), y2)) && throw(ArgumentError("y1 and y2 must be non-negative"))
    # R's lazy defaults are evaluated after the rounding
    n1 === nothing && (n1 = rsum(y1))
    n2 === nothing && (n2 = rsum(y2))
    p === nothing && (p = n1 / (n1 + n2))
    (p <= 0 || p >= 1) && throw(ArgumentError("p must be between 0 and 1"))
    size = y1 .+ y2
    pvalue = ones(length(y1))
    if p == 0.5
        for i in eachindex(size)
            size[i] > 0 || continue
            pvalue[i] = min(2 * rpbinom(min(y1[i], y2[i]), size[i], 0.5), 1)
        end
        return pvalue
    end
    big = size .> 10000
    for i in findall(big)
        pvalue[i] = _chisq_test_2x2(y1[i], y2[i], n1 - y1[i], n2 - y2[i])
    end
    for isize in unique(size[(size .> 0) .& .!big])
        i = findall(==(isize), size)
        d = [rdbinom(k, isize, p) for k in 0:Int(isize)]
        o = r_order(d)
        cumsump = rcumsum(d[o])[r_order(Float64.(o))]
        pvalue[i] = cumsump[Int.(y1[i]) .+ 1]
    end
    return pvalue
end

_rowsum_or_self(y::AbstractMatrix) = size(y, 2) > 1 ? rowsums(y) : Float64.(vec(y))

"""
    exactTestBetaApprox(y1, y2; dispersion=0)

edgeR's `exactTestBetaApprox`: two-group tests for large counts from a beta
approximation to the conditional distribution, with equal-probability
tails.
"""
function exactTestBetaApprox(y1::AbstractMatrix, y2::AbstractMatrix; dispersion=0)
    ntags, n1 = size(y1)
    n2 = size(y2, 2)
    s1 = _rowsum_or_self(y1)
    s2 = _rowsum_or_self(y2)
    disp = dispersion isa Real ? fill(Float64(dispersion), ntags) : Float64.(dispersion)
    y = s1 .+ s2
    mu = y ./ (n1 + n2)
    pvals = ones(ntags)
    all_zero = y .<= 0
    alpha1 = n1 .* mu ./ (1 .+ disp .* mu)
    alpha2 = n2 / n1 .* alpha1
    med = zeros(ntags)
    for i in findall(.!all_zero)
        med[i] = rqbeta(0.5, alpha1[i], alpha2[i])
    end
    for i in 1:ntags
        all_zero[i] && continue
        if (s1[i] + 0.5) / y[i] < med[i]
            pvals[i] = 2 * rpbeta((s1[i] + 0.5) / y[i], alpha1[i], alpha2[i])
        elseif (s1[i] - 0.5) / y[i] > med[i]
            pvals[i] = 2 * rpbeta((s1[i] - 0.5) / y[i], alpha1[i], alpha2[i]; lower_tail=false)
        end
    end
    return pvals
end

"""
    exactTestDoubleTail(y1, y2; dispersion=0, big_count=900)

edgeR's `exactTestDoubleTail`: exact two-group tests conditional on the
total, doubling the smaller tail probability. Poisson genes (dispersion 0)
use [`binomTest`](@ref); genes with both totals above `big_count` use
[`exactTestBetaApprox`](@ref).
"""
function exactTestDoubleTail(y1::AbstractMatrix, y2::AbstractMatrix; dispersion=0, big_count::Real=900)
    ntags, n1 = size(y1)
    n2 = size(y2, 2)
    s1 = round.(_rowsum_or_self(y1))
    s2 = round.(_rowsum_or_self(y2))
    disp = dispersion isa Real ? fill(Float64(dispersion), ntags) : Float64.(dispersion)
    s = s1 .+ s2
    mu = s ./ (n1 + n2)
    mu1 = n1 .* mu
    mu2 = n2 .* mu
    pvals = ones(ntags)
    pois = disp .<= 0
    any(pois) && (pvals[pois] = binomTest(s1[pois], s2[pois]; p=n1 / (n1 + n2)))
    big = (s1 .> big_count) .& (s2 .> big_count)
    any(big) && (pvals[big] = exactTestBetaApprox(y1[big, :], y2[big, :]; dispersion=disp[big]))
    foreach_chunk(ntags) do rows
        for g in rows
            (pois[g] || big[g]) && continue
            left = s1[g] < mu1[g]
            right = s1[g] > mu1[g]
            (left || right) || continue
            p_bot = rdnbinom_mu(s[g], (n1 + n2) / disp[g], s[g])
            size1 = n1 / disp[g]
            size2 = n2 / disp[g]
            xs = left ? (0:Int(s1[g])) : (Int(s1[g]):Int(s[g]))
            p_top = [rdnbinom_mu(x, size1, mu1[g]) * rdnbinom_mu(s[g] - x, size2, mu2[g]) for x in xs]
            pvals[g] = 2 * rsum(p_top) / p_bot
        end
    end
    return min.(pvals, 1)
end

"""
    exactTestBySmallP(y1, y2; dispersion=0)

edgeR's `exactTestBySmallP`: exact two-group tests whose rejection region
is all splits of the total at most as probable as the one observed.
Equal group sizes use [`exactTestDoubleTail`](@ref).
"""
function exactTestBySmallP(y1::AbstractMatrix, y2::AbstractMatrix; dispersion=0)
    ntags, n1 = size(y1)
    size(y2, 1) == ntags || throw(DimensionMismatch("Number of rows of y1 not equal to number of rows of y2"))
    n2 = size(y2, 2)
    n1 == n2 && return exactTestDoubleTail(y1, y2; dispersion)
    sum1 = round.(rowsums(y1))
    sum2 = round.(rowsums(y2))
    N = sum1 .+ sum2
    mu = N ./ (n1 + n2)
    all(==(0), dispersion) && return binomTest(sum1, sum2; p=n1 / (n1 + n2))
    any(==(0), dispersion) && throw(ArgumentError("dispersion must be either all zero or all positive"))
    disp = dispersion isa Real ? fill(Float64(dispersion), ntags) : Float64.(dispersion)
    r = 1 ./ disp
    pvals = ones(ntags)
    foreach_chunk(ntags) do rows
        for i in rows
            N[i] == 0 && continue
            ind = 0:Int(N[i])
            p_top = [rdnbinom_mu(k, n1 * r[i], n1 * mu[i]) * rdnbinom_mu(N[i] - k, n2 * r[i], n2 * mu[i]) for k in ind]
            p_obs = rdnbinom_mu(sum1[i], n1 * r[i], n1 * mu[i]) * rdnbinom_mu(sum2[i], n2 * r[i], n2 * mu[i])
            p_bot = rdnbinom_mu(N[i], (n1 + n2) * r[i], (n1 + n2) * mu[i])
            pvals[i] = rsum(p_top[p_top .<= p_obs] ./ p_bot)
        end
    end
    # edgeR 5.0.0 returns min(pvals, 1), a single number; pmin is meant
    return min.(pvals, 1)
end

"""
    exactTestByDeviance(y1, y2; dispersion=0)

edgeR's `exactTestByDeviance`: exact two-group tests whose rejection region
is all splits of the total with deviance at least that observed (a
conditional likelihood ratio test). Equal group sizes use
[`exactTestDoubleTail`](@ref).
"""
function exactTestByDeviance(y1::AbstractMatrix, y2::AbstractMatrix; dispersion=0)
    ntags, n1 = size(y1)
    size(y2, 1) == ntags || throw(DimensionMismatch("Number of rows of y1 not equal to number of rows of y2"))
    n2 = size(y2, 2)
    n1 == n2 && return exactTestDoubleTail(y1, y2; dispersion)
    sum1 = round.(Int, rowsums(y1))
    sum2 = round.(Int, rowsums(y2))
    all(==(0), dispersion) && return binomTest(sum1, sum2; p=n1 / (n1 + n2))
    any(==(0), dispersion) && throw(ArgumentError("dispersion must be either all zero or all positive"))
    disp = dispersion isa Real ? fill(Float64(dispersion), ntags) : Float64.(dispersion)
    length(disp) == ntags || throw(DimensionMismatch("dispersion does not match the number of rows"))
    pvals = ones(ntags)
    nlib = n1 + n2
    foreach_chunk(ntags) do rows
        for tag in rows
            sum1[tag] == 0 && sum2[tag] == 0 && continue
            # exact_test_by_dev.c
            stotal = sum1[tag] + sum2[tag]
            mu = stotal / nlib
            mu1, mu2 = mu * n1, mu * n2
            r1, r2 = n1 / disp[tag], n2 / disp[tag]
            p = r1 / (r1 + mu1)
            phi1, phi2 = 1 / r1, 1 / r2
            obsdev = unit_nb_deviance(Float64(sum1[tag]), mu1, phi1) + unit_nb_deviance(Float64(sum2[tag]), mu2, phi2)
            pv = 0.0
            j = 0
            while j <= stotal
                if obsdev <= unit_nb_deviance(Float64(j), mu1, phi1) + unit_nb_deviance(Float64(stotal - j), mu2, phi2)
                    pv += rdnbinom(j, r1, p) * rdnbinom(stotal - j, r2, p)
                else
                    break
                end
                j += 1
            end
            for k in 0:(stotal - j)
                if obsdev <= unit_nb_deviance(Float64(k), mu2, phi2) + unit_nb_deviance(Float64(stotal - k), mu1, phi1)
                    pv += rdnbinom(k, r2, p) * rdnbinom(stotal - k, r1, p)
                else
                    break
                end
            end
            totalr = r1 + r2
            pvals[tag] = pv / rdnbinom(stotal, totalr, totalr / (totalr + mu1 + mu2))
        end
    end
    return min.(pvals, 1)
end

"""
    exactTest(y::DGEList; pair=(1, 2), dispersion="auto", rejection_region="doubletail",
              big_count=900, prior_count=0.125)

Exact tests for differences between two groups of negative binomial counts
(edgeR's `exactTest`), on pseudo-counts equalized to a common library
size. `pair` gives the groups by level number or name; the log fold change
is the second relative to the first. `dispersion` is `"auto"` (the most
gene-specific available), `"common"`, `"trended"`, `"tagwise"` or numbers.
`rejection_region` is `"doubletail"` (twice the smaller tail),
`"deviance"` or `"smallp"`. Fold changes are shrunk by `prior_count`.
Returns a [`DGEExact`](@ref).
"""
function exactTest(object::DGEList; pair=(1, 2), dispersion="auto", rejection_region="doubletail",
                   big_count::Real=900, prior_count::Real=0.125)
    length(pair) == 2 || throw(ArgumentError("Pair must be of length 2."))
    rejection_region = String(rejection_region)
    rejection_region in ("doubletail", "deviance", "smallp") ||
        throw(ArgumentError("rejection_region must be \"doubletail\", \"deviance\" or \"smallp\""))
    levs = String.(string.(levels(object.samples.group)))
    pairv = eltype(pair) <: Integer ? levs[collect(pair)] : String.(string.(collect(pair)))
    all(in(levs), pairv) ||
        throw(ArgumentError("At least one element of given pair is not a group.\n Groups are: " * join(levs, " ")))

    ntags = size(object, 1)
    dispersion === nothing && (dispersion = "auto")
    if dispersion isa AbstractString
        dispersion in ("auto", "common", "trended", "tagwise") ||
            throw(ArgumentError("dispersion must be \"auto\", \"common\", \"trended\" or \"tagwise\""))
        dispersion = dispersion == "common" ? object.common_dispersion :
                     dispersion == "trended" ? object.trended_dispersion :
                     dispersion == "tagwise" ? object.tagwise_dispersion : getDispersion(object)
        dispersion === nothing && throw(ArgumentError("specified dispersion not found in object"))
        isnan(first(dispersion)) && throw(ArgumentError("dispersion is NA"))
    end
    length(dispersion) in (1, ntags) ||
        throw(ArgumentError("Dispersion provided by user must have length either 1 or the number of tags in the DGEList object."))
    disp = length(dispersion) == 1 ? fill(Float64(first(dispersion)), ntags) : Float64.(collect(dispersion))

    # Reduce to the two groups
    group = String.(string.(object.samples.group))
    j = in(pairv).(group)
    y = Float64.(object.counts[:, j])
    lib_size = object.samples.lib_size[j] .* object.samples.norm_factors[j]
    group = group[j]
    offset = log.(lib_size)
    lib_size_average = exp(rmean(offset))

    # Log fold changes, shrunk by prior counts
    pc = prior_count .* lib_size ./ rmean(lib_size)
    offset_aug = log.(lib_size .+ 2 .* pc)
    j1 = group .== pairv[1]
    n1 = count(j1)
    n1 == 0 && throw(ArgumentError("No libraries for $(pairv[1])"))
    j2 = group .== pairv[2]
    n2 = count(j2)
    n2 == 0 && throw(ArgumentError("No libraries for $(pairv[2])"))
    y1 = y[:, j1]
    y2 = y[:, j2]
    abundance1 = mglmOneGroup(y1 .+ pc[j1]'; offset=offset_aug[j1], dispersion=disp)
    abundance2 = mglmOneGroup(y2 .+ pc[j2]'; offset=offset_aug[j2], dispersion=disp)
    logFC = (abundance2 .- abundance1) ./ log(2)

    # Equalize library sizes
    e = exp.(mglmOneGroup(y; dispersion=disp, offset))
    q1 = q2qnbinom(y1, e .* lib_size[j1]', repeat(e .* lib_size_average, 1, n1); dispersion=disp)
    q2 = q2qnbinom(y2, e .* lib_size[j2]', repeat(e .* lib_size_average, 1, n2); dispersion=disp)

    pvals = rejection_region == "doubletail" ? exactTestDoubleTail(q1, q2; dispersion=disp, big_count) :
            rejection_region == "deviance" ? exactTestByDeviance(q1, q2; dispersion=disp) :
            exactTestBySmallP(q1, q2; dispersion=disp)

    alc = object.AveLogCPM === nothing ? aveLogCPM(object) : object.AveLogCPM
    table = DataFrame(rownames=make_unique(object.rownames), logFC=logFC, logCPM=alc, PValue=pvals)
    return DGEExact(table, pairv, object.genes)
end
