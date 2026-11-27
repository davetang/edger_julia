# Port of edgeR 5.0.0's older GLM dispersion functions: R/estimateGLMTrendedDisp.R,
# R/dispBinTrend.R, R/cutWithMinN.R, R/dispCoxReidPowerTrend.R,
# R/dispCoxReidSplineTrend.R, R/dispPearson.R, R/dispDeviance.R and
# R/estimateGLMRobustDisp.R.
# Original authors: Davis McCarthy, Gordon Smyth, Yunshun Chen, Xiaobei Zhou.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    cutWithMinN(x; intervals=2, min_n=1, jitter=nothing, rng=Random.default_rng())

edgeR's `cutWithMinN`: cut `x` into `intervals` groups, as evenly spaced as
possible subject to at least `min_n` values in each. Returns `(group,
breaks)`. As in edgeR, `x` is first jittered by `1e-10 * (u - 0.5)` with
`u` uniform; pass the uniforms as `jitter` to reproduce R (`runif(length(x))`
drawn in the same state), or a function `n -> uniforms` to supply a stream
across several calls; otherwise they are drawn from `rng`.
"""
function cutWithMinN(x::AbstractVector{<:Real}; intervals::Integer=2, min_n::Integer=1, jitter=nothing,
                     rng=Random.default_rng())
    x = Float64.(x)
    nx = length(x)
    nx < intervals * min_n && throw(ArgumentError("too few observations: length(x) < intervals*min.n"))
    intervals == 1 && return (group=ones(Int, nx), breaks=nothing)
    u = jitter === nothing ? rand(rng, nx) : jitter isa Function ? Float64.(jitter(nx)) : Float64.(jitter)
    x = x .+ (1e-10) .* (u .- 0.5)

    breaks_eqx = rseq(minimum(x), maximum(x), intervals + 1)
    breaks_eqx[1] -= 1
    breaks_eqx[end] += 1
    breaks_eqn = [rquantile(x, p) for p in rseq(0, 1, intervals + 1)]
    breaks_eqn[1] -= 1
    breaks_eqn[end] += 1

    ok(z) = all(>=(min_n), [count(==(k), z) for k in 1:maximum(z)])   # tabulate(z)
    z = rcut(x, intervals)
    ok(z) && return (group=z, breaks=breaks_eqx)
    breaks = breaks_eqx
    for i in 1:9
        breaks = (i .* breaks_eqn .+ (10 - i) .* breaks_eqx) ./ 10
        z = rcut(x, breaks)
        ok(z) && return (group=z, breaks=breaks)
    end
    # edgeR "tries equally spaced by quantiles" with the last breaks again
    z = rcut(x, breaks)
    ok(z) && return (group=z, breaks=breaks)
    # Otherwise, order by x
    o = r_order(x)
    n = fill(nx ÷ intervals, intervals)
    nresid = nx - intervals * n[1]
    nresid > 0 && (n[1:nresid] .+= 1)
    zz = reduce(vcat, [fill(k, n[k]) for k in 1:intervals])
    z = similar(zz)
    z[o] = zz
    return (group=z, breaks=breaks_eqn)
end

"""
    dispBinTrend(y; design=nothing, offset=nothing, df=5, span=0.3, min_n=400, method_bin="CoxReid",
                 method_trend="spline", AveLogCPM=nothing, weights=nothing, jitter=nothing)

edgeR's `dispBinTrend`: common dispersions in bins of genes by abundance,
then a natural spline (`method_trend = "spline"`) or lowess (`"loess"`)
trend through them (linear interpolation for fewer than 7 bins). Returns
`(AveLogCPM, dispersion, bin_AveLogCPM, bin_dispersion)`. `jitter` is
passed to [`cutWithMinN`](@ref).
"""
function dispBinTrend(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, df::Integer=5, span::Real=0.3,
                      min_n::Integer=400, method_bin="CoxReid", method_trend="spline", AveLogCPM=nothing,
                      weights=nothing, jitter=nothing, rng=Random.default_rng())
    Y = Matrix{Float64}(y)
    ntags, nlibs = size(Y)
    pos = rowsums(Y) .> 0
    any(pos) || return (AveLogCPM=AveLogCPM, dispersion=zeros(ntags), bin_AveLogCPM=nothing, bin_dispersion=nothing)
    npostags = count(pos)
    X = design === nothing ? ones(nlibs, 1) : Matrix{Float64}(design)
    offset === nothing && (offset = log.(colsums(Y)))
    O = Matrix(expand(offset, ntags, nlibs; byrow=true))
    method_trend in ("spline", "loess") || throw(ArgumentError("method_trend must be \"spline\" or \"loess\""))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(Y; offset=O, weights))
    W = weights === nothing ? nothing : Matrix(expand(weights, ntags, nlibs; byrow=true))

    group = Int.(pos)
    if npostags < 100
        nbins = 1
    else
        nbins = min(floor(Int, npostags^0.4), 1000)
        min_n = min(min_n, npostags ÷ nbins)
    end
    if min_n < 50
        nbins = npostags ÷ 50
        min_n = 50
    end
    nbins > 1 && (group[pos] = cutWithMinN(AveLogCPM[pos]; intervals=nbins, min_n, jitter, rng).group)

    bin_d = zeros(nbins)
    bin_A = zeros(nbins)
    for i in 1:nbins
        bin = group .== i
        binAve = AveLogCPM[bin]
        bin_d[i] = estimateGLMCommonDisp(Y[bin, :]; design=X, method=method_bin, offset=O[bin, :], min_row_sum=0,
                                         weights=W === nothing ? nothing : W[bin, :], AveLogCPM=binAve)
        bin_A[i] = rmean(binAve)
    end
    nbins == 1 && return (AveLogCPM=AveLogCPM, dispersion=fill(bin_d[1], ntags), bin_AveLogCPM=bin_A,
                          bin_dispersion=bin_d)
    if nbins < 7
        dispersion = _approx_rule2_mean(bin_A, sqrt.(bin_d), AveLogCPM) .^ 2
        return (AveLogCPM=AveLogCPM, dispersion=dispersion, bin_AveLogCPM=bin_A, bin_dispersion=bin_d)
    end
    if method_trend == "spline"
        p1 = (1:df-1) ./ df
        knots1 = [rquantile(bin_A, p) for p in p1]
        r = extrema(bin_A)
        knots2 = r[1] .+ p1 .* (r[2] - r[1])
        knots = 0.3 .* knots1 .+ 0.7 .* knots2
        basisbins = ns(bin_A; df, knots, intercept=true)
        beta = lm_fit(basisbins.basis, sqrt.(bin_d)).coefficients
        dispersion = (predict_ns(basisbins, AveLogCPM) * beta) .^ 2
    else
        fit = loessFit(sqrt.(bin_d), bin_A; span, iterations=1)
        dispersion = _approx_rule2_mean(bin_A, fit, AveLogCPM) .^ 2
    end
    return (AveLogCPM=AveLogCPM, dispersion=dispersion, bin_AveLogCPM=bin_A, bin_dispersion=bin_d)
end

# Genes with counts, their rows of y and offset, and a systematic subset
function _nonzero_subset(y, offset, AveLogCPM, subset)
    Y = Matrix{Float64}(y)
    ntags, nlibs = size(Y)
    offset === nothing && (offset = 0.0)
    O = Matrix(expand(offset, ntags, nlibs; byrow=true))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(Y; offset=O))
    all_zero = rowsums(Y) .== 0
    a = AveLogCPM[.!all_zero]
    i = systematicSubset(subset, a)
    return (Y=Y[.!all_zero, :], O=O[.!all_zero, :], a=a, i=i, all_zero=all_zero, AveLogCPM=AveLogCPM)
end

_neg_sum_apl(disp, y, X, O) = try
    -rsum(adjustedProfileLik(disp, y, X, O))
catch e
    e isa InterruptException && rethrow()
    1e10
end

"""
    dispCoxReidPowerTrend(y, design; offset=nothing, subset=10000, AveLogCPM=nothing)

edgeR's `dispCoxReidPowerTrend`: a trend `dispersion = exp(a + b * A) +
exp(c)` in abundance `A`, fitted by maximizing the summed Cox-Reid
adjusted profile likelihood with R's Nelder-Mead `optim`. Returns
`(par, value, counts, convergence, dispersion, AveLogCPM)`.
"""
function dispCoxReidPowerTrend(y::AbstractMatrix{<:Real}, design::AbstractMatrix{<:Real}; offset=nothing,
                               subset=10000, AveLogCPM=nothing)
    X = Matrix{Float64}(design)
    s = _nonzero_subset(y, offset, AveLogCPM, subset)
    ys, Os, as = s.Y[s.i, :], s.O[s.i, :], s.a[s.i]
    fun(par) = _neg_sum_apl(exp.(par[1] .+ par[2] .* as) .+ exp(par[3]), ys, X, Os)
    out = nmmin(fun, [log(0.1), 0.0, -5.0])
    disp = exp.(out.par[1] .+ out.par[2] .* s.AveLogCPM) .+ exp(out.par[3])
    return (out..., dispersion=disp, AveLogCPM=s.AveLogCPM)
end

"""
    dispCoxReidSplineTrend(y, design; offset=nothing, df=5, subset=10000, AveLogCPM=nothing)

edgeR's `dispCoxReidSplineTrend`: a natural spline trend of log dispersion
in abundance, fitted by maximizing the summed Cox-Reid adjusted profile
likelihood with R's Nelder-Mead `optim`. Returns `(par, value, counts,
convergence, dispersion, AveLogCPM)`.
"""
function dispCoxReidSplineTrend(y::AbstractMatrix{<:Real}, design::AbstractMatrix{<:Real}; offset=nothing,
                                df::Integer=5, subset=10000, AveLogCPM=nothing)
    X = Matrix{Float64}(design)
    s = _nonzero_subset(y, offset, AveLogCPM, subset)
    a = s.a
    p1 = (1:df-1) ./ df
    knots1 = [rquantile(a, p) for p in p1]
    r = extrema(a)
    knots2 = r[1] .+ p1 .* (r[2] - r[1])
    knots = 0.3 .* knots1 .+ 0.7 .* knots2
    B = hcat(ones(length(a)), ns(a; df, knots).basis)
    Bi, ys, Os, as = B[s.i, :], s.Y[s.i, :], s.O[s.i, :], a[s.i]
    fun(par) = _neg_sum_apl(vec(exp.(Bi * par .- as)), ys, X, Os)
    par0 = zeros(df + 1)
    par0[1] = rmedian(as) + log(0.1)
    out = nmmin(fun, par0)
    disp_nonzero = vec(exp.(B * out.par .- a))
    disp = fill(NaN, size(y, 1))
    disp[s.all_zero] .= disp_nonzero[argmin(a)]
    disp[.!s.all_zero] = disp_nonzero
    return (out..., dispersion=disp, AveLogCPM=s.AveLogCPM)
end

"""
    estimateGLMTrendedDisp(y::DGEList; design=nothing, method="auto", kwargs...)
    estimateGLMTrendedDisp(counts; design=nothing, offset=nothing, AveLogCPM=nothing, method="auto",
                           weights=nothing, kwargs...)

Dispersions trended on abundance (edgeR's `estimateGLMTrendedDisp`).
`method` is `"bin.spline"` or `"bin.loess"` ([`dispBinTrend`](@ref)),
`"power"` ([`dispCoxReidPowerTrend`](@ref)), `"spline"`
([`dispCoxReidSplineTrend`](@ref)), or `"auto"`: `"power"` for fewer than
200 genes, otherwise `"bin.spline"`. The design defaults to an intercept
only. Further keywords go to the method (e.g. `jitter` for the bin
methods). The `DGEList` method sets `trended_dispersion` and
`trend_method`.
"""
function estimateGLMTrendedDisp(y::DGEList; design=nothing, method="auto", kwargs...)
    out = copy(y)
    out.AveLogCPM === nothing && (out.AveLogCPM = aveLogCPM(y))
    method = String(method)
    method == "auto" && (method = size(y, 1) < 200 ? "power" : "bin.spline")
    out.trend_method = method
    out.trended_dispersion = estimateGLMTrendedDisp(y.counts; design, offset=getOffset(y), AveLogCPM=out.AveLogCPM,
                                                    method, weights=y.weights, kwargs...)
    return out
end

function estimateGLMTrendedDisp(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, AveLogCPM=nothing,
                                method="auto", weights=nothing, kwargs...)
    ntags, nlibs = size(y)
    ntags == 0 && return Float64[]
    X = design === nothing ? ones(nlibs, 1) : Matrix{Float64}(design)
    if size(X, 2) >= nlibs
        @warn "No residual df: cannot estimate dispersion"
        return fill(NaN, ntags)
    end
    offset === nothing && (offset = log.(colsums(y)))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(y; offset, weights))
    method = String(method)
    method in ("auto", "bin.spline", "bin.loess", "power", "spline") ||
        throw(ArgumentError("method must be \"auto\", \"bin.spline\", \"bin.loess\", \"power\" or \"spline\""))
    method == "auto" && (method = ntags < 200 ? "power" : "bin.spline")
    trend = method == "bin.spline" ? dispBinTrend(y; design=X, offset, method_trend="spline", AveLogCPM, weights, kwargs...) :
            method == "bin.loess" ? dispBinTrend(y; design=X, offset, method_trend="loess", AveLogCPM, weights, kwargs...) :
            method == "power" ? dispCoxReidPowerTrend(y, X; offset, AveLogCPM, kwargs...) :
            dispCoxReidSplineTrend(y, X; offset, AveLogCPM, kwargs...)
    return trend.dispersion
end

# ---------------------------------------------------------------------------
# Pearson and deviance estimators of the common dispersion

# Row-sum filter and systematic subset shared by dispPearson and dispDeviance
function _filter_subset(y, offset, min_row_sum, subset, AveLogCPM)
    Y = Matrix{Float64}(y)
    nr, nc = size(Y)
    offset === nothing && (offset = 0.0)
    O = Matrix(expand(offset, nr, nc; byrow=true))
    small = rowsums(Y) .< min_row_sum
    if any(small)
        Y = Y[.!small, :]
        O = O[.!small, :]
        AveLogCPM === nothing || (AveLogCPM = AveLogCPM[.!small])
    end
    size(Y, 1) < 1 && throw(ArgumentError("no data rows with required number of counts"))
    if subset !== nothing && subset <= size(Y, 1) / 2
        AveLogCPM === nothing && (AveLogCPM = aveLogCPM(Y; offset=O))
        i = systematicSubset(subset, AveLogCPM)
        Y = Y[i, :]
        O = O[i, :]
    end
    return Y, O
end

"""
    dispPearson(y; design=nothing, offset=nothing, min_row_sum=5, subset=10000, AveLogCPM=nothing,
                tol=1e-6, initial_dispersion=0.1)

edgeR's `dispPearson`: the common dispersion that makes the mean Pearson
statistic equal its residual degrees of freedom, by Newton iteration with
the means from a fit at `initial_dispersion`.
"""
function dispPearson(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, min_row_sum::Real=5, subset=10000,
                     AveLogCPM=nothing, tol::Real=1e-6, initial_dispersion::Real=0.1)
    X = design === nothing ? ones(size(y, 2), 1) : Matrix{Float64}(design)
    Y, O = _filter_subset(y, offset, min_row_sum, subset, AveLogCPM)
    fit = glmFit(Y; design=X, dispersion=initial_dispersion, offset=O, prior_count=0)
    mu = fit.fitted_values
    nlibs = size(Y, 2)
    one = (nlibs - size(X, 2)) / nlibs
    phi = 0.0
    pos = mu .> 0
    yv = Y[pos]
    mv = mu[pos]
    s2 = (yv .- mv) .^ 2
    iter = 0
    while true
        iter += 1
        Q = rmean(s2 ./ mv ./ (1 .+ phi .* mv))
        dQ = rmean(s2 ./ (1 .+ phi .* mv) .^ 2)
        dif = (Q - one) / dQ
        dif < 0 && break
        phi += dif
        dif < tol && break
        if iter > 100
            @warn "iteration limit reached"
            break
        end
    end
    return phi
end

"""
    dispDeviance(y; design=nothing, offset=nothing, interval=(0, 4), tol=1e-5, min_row_sum=5,
                 subset=10000, AveLogCPM=nothing, robust=false)

edgeR's `dispDeviance`: the common dispersion that makes the mean (or with
`robust`, a quantile) of the residual deviances equal the residual degrees
of freedom, by R's `uniroot` on `dispersion^0.25`.
"""
function dispDeviance(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, interval=(0, 4), tol::Real=1e-5,
                      min_row_sum::Real=5, subset=10000, AveLogCPM=nothing, robust::Bool=false)
    X = design === nothing ? ones(size(y, 2), 1) : Matrix{Float64}(design)
    minimum(interval) < 0 && throw(ArgumentError("please give a non-negative interval for the dispersion"))
    Y, O = _filter_subset(y, offset, min_row_sum, subset, AveLogCPM)
    Df = size(Y, 2) - size(X, 2)
    p = rpchisq(Df, Df)
    bias(dev) = robust ? rquantile(dev, p) - Df : rmean(dev) - Df
    fun(par) = bias(glmFit(Y; design=X, dispersion=par^4, offset=O, prior_count=0).deviance)
    # As in edgeR, the end points are checked at par = interval (dispersion
    # interval^4), but the root is sought in interval^0.25
    fun(interval[1]) <= 0 && return Float64(interval[1])
    if fun(interval[2]) > 0
        @warn "dispersion estimate above interval upper limit"
        return Float64(interval[2])
    end
    out = uniroot(fun, interval[1]^0.25, interval[2]^0.25; tol)
    return out.root^4
end

# ---------------------------------------------------------------------------
# estimateGLMRobustDisp

# Residuals of a fit (edgeR's .calcResid)
function _calc_resid(fit::DGEGLM, residual_type::AbstractString)
    mu = fit.fitted_values
    disp = Matrix(expand(fit.dispersion, size(mu)...; byrow=false))
    yi = fit.counts
    if residual_type == "pearson"
        res = (yi .- mu) ./ sqrt.(mu .* (1 .+ disp .* mu))
    elseif residual_type == "deviance"
        yy = yi .+ 1e-5
        r = 2 .* (yy .* log.(yy ./ mu) .+ (yy .+ 1 ./ disp) .* log.((mu .+ 1 ./ disp) ./ (yy .+ 1 ./ disp)))
        r[mu .== 0] .= 0
        res = sign.(yy .- mu) .* sqrt.(r)
    else
        throw(ArgumentError("residual_type must be \"pearson\" or \"deviance\" (\"anscombe\" is not ported)"))
    end
    res[mu .== 0] .= 0
    return res
end

"""
    estimateGLMRobustDisp(y::DGEList; design=nothing, prior_df=10, update_trend=true,
                          trend_method="bin.loess", maxit=6, k=1.345, residual_type="pearson")

edgeR's `estimateGLMRobustDisp`: dispersions robust to outlying counts,
by iteratively down-weighting observations with large residuals (Huber
weights with constant `k`) and re-estimating trended and tagwise
dispersions. Returns a copy of `y` with `weights`, `trended_dispersion`,
`tagwise_dispersion` and `AveLogCPM` set. Residuals are `"pearson"` or
`"deviance"` (edgeR's `"anscombe"` needs numerical integration and is not
ported).
"""
function estimateGLMRobustDisp(y::DGEList; design=nothing, prior_df::Real=10, update_trend::Bool=true,
                               trend_method="bin.loess", maxit::Integer=6, k::Real=1.345, residual_type="pearson",
                               jitter=nothing)
    y = copy(y)
    y.weights = ones(size(y))
    tw = jitter === nothing ? (;) : (jitter=jitter,)
    y.trended_dispersion === nothing && (y = estimateGLMTrendedDisp(y; design, method=trend_method, tw...))
    y.tagwise_dispersion === nothing && (y = estimateGLMTagwiseDisp(y; design, prior_df))
    for _ in 1:maxit
        fit = glmFit(y; design)
        res = _calc_resid(fit, String(residual_type))
        w = k ./ abs.(res)
        w[abs.(res) .<= k] .= 1
        y.weights = w
        y.AveLogCPM = aveLogCPM(y; dispersion=y.trended_dispersion)
        update_trend && (y = estimateGLMTrendedDisp(y; design, method=trend_method, tw...))
        y = estimateGLMTagwiseDisp(y; design, prior_df)
    end
    return y
end
