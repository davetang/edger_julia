# Port of edgeR 5.0.0 dispersion estimation: R/adjustedProfileLik.R and
# src/compute_apl.c; R/estimateDisp.R (estimateDisp in GLM mode, WLEB);
# R/residDF.R (.comboGroups, .residDF); R/dispCoxReid.R with src/coxreid.c;
# R/estimateGLMCommonDisp.R; R/estimateGLMTagwiseDisp.R with
# R/dispCoxReidInterpolateTagwise.R; R/systematicSubset.R; R/getPriorN.R.
# Original authors: Yunshun Chen, Aaron Lun, Gordon Smyth, Davis McCarthy,
# Lizhong Chen. estimateDisp.default last modified 19 Nov 2026.
#
# estimateGLMTrendedDisp, dispPearson and dispDeviance are in trended.jl;
# estimateDisp's classic mode uses classic.jl.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# Adjusted profile likelihood

"""
    compute_apl(y, mu, disp, weights, design, adjust) -> Vector

edgeR's `compute_adj_profile_ll`: the NB log-likelihood of each gene at
fitted means `mu`, minus (if `adjust`) the Cox-Reid adjustment, half the
log-determinant of X'WX from a Bunch-Kaufman factorization (LAPACK sytrf).
"""
function compute_apl(y, mu, disp, weights, design::Matrix{Float64}, adjust::Bool)
    ntag, nlib = size(y)
    nvar = size(design, 2)
    out = zeros(ntag)
    low_value = 1e-10
    log_low_value = log(1e-10)
    foreach_chunk(ntag) do rows
        zwpt = zeros(nlib)
        xtwx = zeros(nvar, nvar)
        for tag in rows
            s = 0.0
            for lib in 1:nlib
                u = mu[tag, lib]
                if u == 0
                    adjust && (zwpt[lib] = 0.0)
                    continue    # zero mean only with a zero count: log-likelihood 0
                end
                # each y is an average of 'weights' counts: work with the sums
                curw = weights[tag, lib]
                curu = u * curw
                cury = y[tag, lib] * curw
                curd = disp[tag, lib] / curw
                loglik = if curd > 0
                    r = 1 / curd
                    logmur = log(curu + r)
                    cury * log(curu) - cury * logmur + r * log(r) - r * logmur + loggamma(cury + r) - loggamma(cury + 1) - loggamma(r)
                else
                    cury * log(curu) - curu - loggamma(cury + 1)
                end
                s += loglik
                adjust && (zwpt[lib] = curu / (1 + curd * curu))
            end
            if adjust
                adj = 0.0
                if nvar == 1
                    for lib in 1:nlib
                        adj += zwpt[lib]
                    end
                    adj = log(abs(adj)) / 2
                else
                    fill!(xtwx, 0.0)
                    compute_xtwx!(xtwx, design, zwpt)
                    A, _, info = LAPACK.sytrf!('U', xtwx)
                    info < 0 && throw(ErrorException("LDL factorization failed for XtWX."))
                    for i in 1:nvar
                        cur = A[i, i]
                        adj = cur < low_value ? adj + log_low_value : adj + log(cur) * 0.5
                    end
                end
                s -= adj
            end
            out[tag] = s
        end
    end
    return out
end

"""
    adjustedProfileLik(dispersion, y, design, offset; weights=nothing, adjust=true,
                       start=nothing, get_coef=false)

Cox-Reid adjusted profile log-likelihood of each gene at the given
dispersion(s), after fitting the GLM. With `get_coef`, returns
`(apl, beta)` with the fitted coefficients (useful as starting values for a
nearby dispersion).
"""
function adjustedProfileLik(dispersion, y::AbstractMatrix{<:Real}, design::AbstractMatrix{<:Real}, offset;
                            weights=nothing, adjust::Bool=true, start=nothing, get_coef::Bool=false)
    X = Matrix{Float64}(design)
    ne = nonEstimable(X)
    ne === nothing || throw(ArgumentError("Design matrix not of full rank. The following coefficients not estimable:\n" * join(ne, " ")))
    offsets = compress_offsets(y; offset)
    disp = compress_dispersions(y, dispersion)
    w = compress_weights(y, weights)
    fit = fit_glm(y, offsets, disp, w, X, 250, 1e-6, start)
    apl = compute_apl(y, fit.fitted_values, disp, w, X, adjust)
    return get_coef ? (apl=apl, beta=fit.coefficients) : apl
end

# ---------------------------------------------------------------------------
# Weighted likelihood empirical Bayes

const TREND_METHODS = ("none", "loess", "locfit", "movingave", "locfit.mixed")

"""
    WLEB(theta, loglik; prior_n=5, covariate=nothing, trend_method="locfit", span=nothing,
         legacy_span=false, overall=true, trend=true, individual=true, m0=nothing, m0_out=false)

Weighted likelihood empirical Bayes for a parameter on a grid `theta`, given
genewise log-likelihoods `loglik` (genes × grid points). The shared
(prior) log-likelihood `m0` is the trend of `loglik` in `covariate`;
returns a NamedTuple with `span` and, as requested, `overall` (the maximum
of the summed likelihood), `trend` (the maximum of `m0` per gene),
`individual` (the maximum of `loglik + prior_n * m0`) and `shared_loglik`.
"""
function WLEB(theta::AbstractVector{<:Real}, loglik::AbstractMatrix{<:Real}; prior_n=5, covariate=nothing,
              trend_method="locfit", span=nothing, legacy_span::Bool=false, overall::Bool=true, trend::Bool=true,
              individual::Bool=true, m0=nothing, m0_out::Bool=false)
    loglik = Matrix{Float64}(loglik)
    ntags, ntheta = size(loglik)
    if covariate === nothing
        trend_method = "none"
    else
        trend_method = String(trend_method)
        trend_method in TREND_METHODS || throw(ArgumentError("trend_method must be one of $(join(TREND_METHODS, ", "))"))
    end
    if span === nothing
        span = legacy_span ? chooseLowessSpan(ntags; small_n=50, min_span=0.25, power=0.5) : chooseLowessSpan(ntags)
    end
    out = Dict{Symbol,Any}(:span => span)
    overall && (out[:overall] = only(maximizeInterpolant(theta, reshape([rsum(view(loglik, :, j)) for j in 1:ntheta], 1, :))))

    if m0 === nothing
        m0 = if trend_method == "movingave"
            o = r_order(covariate)
            movingAverageByCol(loglik[o, :]; width=floor(Int, span * ntags))[invperm(o), :]
        elseif trend_method == "loess"
            loessByCol(loglik, covariate; span).fitted_values
        elseif trend_method == "locfit"
            locfitByCol(loglik, covariate; span, degree=0)
        elseif trend_method == "locfit.mixed"
            deg0 = locfitByCol(loglik, covariate; span, degree=0)
            deg1 = locfitByCol(loglik, covariate; span, degree=1)
            lo, hi = extrema(covariate)
            w = [beta_inc(2.0, 2.0, (c - lo) / (hi - lo))[1] for c in covariate]
            w .* deg0 .+ (1 .- w) .* deg1
        else
            repeat(reshape([rmean(view(loglik, :, j)) for j in 1:ntheta], 1, :), ntags, 1)
        end
    end

    # make each row of m0 unimodal
    if trend_method == "locfit.mixed"
        for i in size(m0, 2):-1:3
            k = findall((m0[:, i] .- m0[:, i-1] .> 0) .& (m0[:, i-1] .- m0[:, i-2] .< 0))
            m0[k, 1:i-2] .= m0[k, i-1]
        end
    end

    trend && (out[:trend] = maximizeInterpolant(theta, m0))
    if individual
        all(isfinite, prior_n) || throw(ArgumentError("prior_n must be finite"))
        out[:individual] = maximizeInterpolant(theta, loglik .+ prior_n .* m0)
    end
    m0_out && (out[:shared_loglik] = m0)
    return NamedTuple(out)
end

# ---------------------------------------------------------------------------
# Residual degrees of freedom with exact zeros

"""
    combo_groups(truths) -> Vector{Vector{Int}}

edgeR's `.comboGroups`: the rows of a logical matrix grouped by their
pattern of trues, in the order of the packed-bits keys edgeR uses.
"""
function combo_groups(truths::AbstractMatrix{Bool})
    nr, nc = size(truths)
    step = 31
    assembly = Vector{Vector{Int}}()
    collected = 0
    while collected < nc
        upper = min(nc - collected, step)
        push!(assembly, [sum(truths[i, collected+b] ? 2^(b - 1) : 0 for b in 1:upper) for i in 1:nr])
        collected += step
    end
    lt(i, j) = begin
        for a in assembly
            a[i] < a[j] && return true
            a[i] > a[j] && return false
        end
        false
    end
    o = sort(collect(1:nr); alg=MergeSort, lt=lt)
    groups = Vector{Vector{Int}}()
    for (k, i) in enumerate(o)
        if k == 1 || any(a[i] != a[o[k-1]] for a in assembly)
            push!(groups, [i])
        else
            push!(groups[end], i)
        end
    end
    return groups
end

"""
    residDF(zero, design)

edgeR's `.residDF`: residual degrees of freedom of each gene after removing
observations whose fitted value is exactly zero (`zero` is genes × samples).
"""
function residDF(zero::AbstractMatrix{Bool}, design::AbstractMatrix{<:Real})
    nlib = size(zero, 2)
    ncoef = size(design, 2)
    nzero = vec(sum(zero; dims=2))
    DF = fill(nlib - ncoef, size(zero, 1))
    DF[nzero .== nlib] .= 0
    somezero = (nzero .> 0) .& (nzero .< nlib)
    if any(somezero)
        zero2 = zero[somezero, :]
        DF2 = nlib .- nzero[somezero]
        for i in combo_groups(zero2)
            zeroi = zero2[i[1], :]
            DF2[i] .-= rqr(design[.!zeroi, :]).rank
        end
        DF[somezero] = max.(DF2, 0)
    end
    return DF
end

# ---------------------------------------------------------------------------
# estimateDisp

"""
    estimateDisp(y::DGEList; design=nothing, prior_df=nothing, trend_method="locfit",
                 tagwise=true, span=nothing, legacy_span=false, min_row_sum=5,
                 grid_length=21, grid_range=(-10, 10), robust=false, winsor_tail_p=(0.05, 0.1),
                 tol=1e-6)
    estimateDisp(counts; design=nothing, group=nothing, lib_size=nothing, offset=nothing,
                 weights=nothing, <same keywords>)

Estimate common, trended and tagwise (genewise) negative binomial
dispersions by weighted likelihood empirical Bayes (edgeR's
`estimateDisp`). Cox-Reid adjusted profile likelihoods are computed on a
grid of `grid_length` dispersions `0.1 * 2^t` for `t` in `grid_range`; the
trend in average log-CPM uses `trend_method` (`"locfit"`, `"loess"`,
`"movingave"`, `"locfit.mixed"` or `"none"`); tagwise estimates are
squeezed towards the trend with prior degrees of freedom `prior_df`,
estimated from the data by default.

For a `DGEList`, returns a copy with `common_dispersion`,
`trended_dispersion`, `tagwise_dispersion`, `AveLogCPM`, `trend_method`,
`prior_df`, `prior_n` and `span` set. For a matrix, returns a NamedTuple.

With `robust = true` the prior degrees of freedom are estimated robustly, so
outlying genes are squeezed less; `prior_df` and `prior_n` are then one
value per gene (`Inf` for genes below `min_row_sum`).

Only the GLM mode (a `design` is given, or an offset matrix) is ported so
far.
"""
function estimateDisp(y::DGEList; design=nothing, prior_df=nothing, trend_method="locfit", tagwise::Bool=true,
                      span=nothing, legacy_span::Bool=false, min_row_sum::Real=5, grid_length::Integer=21,
                      grid_range=(-10, 10), robust::Bool=false, winsor_tail_p=(0.05, 0.1), tol::Real=1e-6)
    lib_size = y.samples.lib_size .* y.samples.norm_factors
    d = estimateDisp(y.counts; design, group=y.samples.group, lib_size, offset=getOffset(y), prior_df,
                     trend_method, tagwise, span, legacy_span, min_row_sum, grid_length, grid_range,
                     robust, winsor_tail_p, tol, weights=y.weights)
    out = copy(y)
    out.common_dispersion = d.common_dispersion
    out.trended_dispersion = d.trended_dispersion
    tagwise && (out.tagwise_dispersion = d.tagwise_dispersion)
    out.AveLogCPM = aveLogCPM(out)
    out.trend_method = String(trend_method)
    tofloat(x) = x === nothing ? nothing : x isa Real ? Float64(x) : Float64.(x)
    out.prior_df = tofloat(get(d, :prior_df, nothing))
    out.prior_n = tofloat(get(d, :prior_n, nothing))
    out.span = tofloat(get(d, :span, nothing))
    return out
end

function estimateDisp(y::AbstractMatrix{<:Real}; design=nothing, group=nothing, lib_size=nothing, offset=nothing,
                      prior_df=nothing, trend_method="locfit", tagwise::Bool=true, span=nothing,
                      legacy_span::Bool=false, min_row_sum::Real=5, grid_length::Integer=21, grid_range=(-10, 10),
                      robust::Bool=false, winsor_tail_p=(0.05, 0.1), tol::Real=1e-6, weights=nothing)
    ntags, nlibs = size(y)
    ntags == 0 && return (span=span, prior_df=prior_df, prior_n=nothing)
    trend_method = String(trend_method)
    trend_method in TREND_METHODS || throw(ArgumentError("trend_method must be one of $(join(TREND_METHODS, ", "))"))

    g = group === nothing ? categorical(fill("1", nlibs)) : droplevels!(categorical(collect(group)))
    length(g) == nlibs || throw(DimensionMismatch("Incorrect length of group."))
    lib_size === nothing && (lib_size = colsums(y))
    length(lib_size) == nlibs || throw(DimensionMismatch("Incorrect length of lib_size."))
    offsets = compress_offsets(y; lib_size, offset)

    # A dense offset needs a design matrix
    if !rowrepeated(offsets) && design === nothing
        design = length(levels(g)) > 1 ? group_design(g)[1] : ones(nlibs, 1)
    end
    w = compress_weights(y, weights)

    # Genes with enough counts
    sel = rowsums(y) .>= min_row_sum
    sely = Matrix{Float64}(y[sel, :])
    seloffset = Matrix{Float64}(offsets[sel, :])
    selweights = Matrix{Float64}(w[sel, :])
    nsel = count(sel)

    # Dispersion grid
    spline_pts = rseq(grid_range[1], grid_range[2], grid_length)
    spline_disp = 0.1 .* 2 .^ spline_pts
    l0 = zeros(nsel, grid_length)
    no_disp = (common_dispersion=NaN, trended_dispersion=fill(NaN, ntags), tagwise_dispersion=fill(NaN, ntags))

    if design === nothing
        # Classic mode: conditional likelihoods of pseudo-counts
        @info "Using classic mode."
        X = length(levels(g)) == 1 ? ones(nlibs, 1) : group_design(g)[1]
        if all(<=(1), [count(==(l), g) for l in levels(g)])
            @warn "There is no replication, setting dispersion to NA."
            return no_disp
        end
        eq = equalizeLibSizes(y; group=g, dispersion=0.01, lib_size)
        ysplit = splitIntoGroups(eq.pseudo_counts[sel, :]; group=g)
        delta = roptimize(d -> commonCondLogLikDerDelta(ysplit, d; der=0), 1e-4, 100 / (100 + 1); maximum=true, tol)
        disp = delta / (1 - delta)
        eq = equalizeLibSizes(y; group=g, dispersion=disp, lib_size)
        ysplit = splitIntoGroups(eq.pseudo_counts[sel, :]; group=g)
        grid_vals = spline_disp ./ (1 .+ spline_disp)
        for j in 1:grid_length, gr in ysplit
            l0[:, j] = condLogLikDerDelta(gr, grid_vals[j]; der=0) .+ l0[:, j]
        end
    else
        X = Matrix{Float64}(design)
        if size(X, 2) >= nlibs
            @warn "No residual df: setting dispersion to NA"
            return no_disp
        end
        _glm_grid_loglik!(l0, X, sely, seloffset, selweights, spline_disp)
    end

    _estimateDisp_rest(y, l0, X, sel, sely, seloffset, selweights, spline_pts, ntags, nlibs, lib_size, weights;
                       prior_df, trend_method, tagwise, span, legacy_span, robust, winsor_tail_p)
end

# The GLM-mode grid of adjusted profile likelihoods (estimateDisp.default)
function _glm_grid_loglik!(l0, X, sely, seloffset, selweights, spline_disp)
    grid_length = length(spline_disp)
    # Observations with zero means are dropped from each gene's design
    glmfit = glmFit(sely; design=X, offset=seloffset, dispersion=0.05, prior_count=0)
    zerofit = (glmfit.counts .< 1e-4) .& (glmfit.fitted_values .< 1e-4)
    for subg in combo_groups(zerofit)
        nz = .!zerofit[subg[1], :]
        any(nz) || continue
        if all(nz)
            redesign = X
        else
            redesign = X[nz, :]
            q = rqr(redesign)
            redesign = redesign[:, q.pivot[1:q.rank]]
            size(redesign, 1) == size(redesign, 2) && continue
        end
        cury = sely[subg, nz]
        curo = seloffset[subg, nz]
        curw = selweights[subg, nz]
        last_beta = nothing
        for i in 1:grid_length
            out = adjustedProfileLik(spline_disp[i], cury, redesign, curo; weights=curw, start=last_beta, get_coef=true)
            l0[subg, i] = out.apl
            last_beta = out.beta
        end
    end
    return l0
end

# estimateDisp.default from the grid likelihoods on: common dispersion,
# trend, prior degrees of freedom and tagwise dispersions
function _estimateDisp_rest(y, l0, X, sel, sely, seloffset, selweights, spline_pts, ntags, nlibs, lib_size, weights;
                            prior_df, trend_method, tagwise, span, legacy_span, robust, winsor_tail_p)
    grid_length = length(spline_pts)
    nsel = count(sel)

    # Common dispersion
    overall = only(maximizeInterpolant(spline_pts, reshape([rsum(view(l0, :, j)) for j in 1:grid_length], 1, :)))
    common_dispersion = 0.1 * 2^overall

    # Trend
    if trend_method != "none"
        AveLogCPM = aveLogCPM(y; lib_size, dispersion=common_dispersion, weights)
        out1 = WLEB(spline_pts, l0; covariate=AveLogCPM[sel], trend_method, span, legacy_span,
                    overall=false, individual=false, m0_out=true)
        span = out1.span
        m0 = out1.shared_loglik
        disp_trend = 0.1 .* 2 .^ out1.trend
        trended_dispersion = fill(disp_trend[argmin(AveLogCPM[sel])], ntags)
        trended_dispersion[sel] = disp_trend
    else
        AveLogCPM = nothing
        # edgeR builds this with ntags rows, which fails whenever genes were
        # filtered by min_row_sum; one row per kept gene is what WLEB needs
        m0 = repeat(reshape([rmean(view(l0, :, j)) for j in 1:grid_length], 1, :), nsel, 1)
        disp_trend = common_dispersion
        trended_dispersion = nothing
    end

    tagwise || return (common_dispersion=common_dispersion, trended_dispersion=trended_dispersion)

    # Prior degrees of freedom from the quasi-likelihood dispersions
    if prior_df === nothing
        glmfit = glmFit(sely; offset=seloffset, weights=selweights, design=X, dispersion=disp_trend, prior_count=0)
        zerofit = (glmfit.counts .< 1e-4) .& (glmfit.fitted_values .< 1e-4)
        df_residual = residDF(zerofit, X)
        s2 = glmfit.deviance ./ df_residual
        s2[df_residual .== 0] .= 0
        s2 = max.(s2, 0)
        fit = squeezeVar(s2, df_residual; covariate=AveLogCPM === nothing ? nothing : AveLogCPM[sel],
                         robust, winsor_tail_p)
        prior_df = fit.df_prior
    end
    ncoefs = size(X, 2)
    prior_n = prior_df ./ (nlibs - ncoefs)

    tagwise_dispersion = trend_method != "none" ? copy(trended_dispersion) : fill(common_dispersion, ntags)

    too_large = prior_n .> 1e6
    if !all(too_large)
        temp_n = prior_n isa Real ? (too_large ? 1e6 : prior_n) : ifelse.(too_large, 1e6, prior_n)
        out2 = WLEB(spline_pts, l0; prior_n=temp_n, covariate=AveLogCPM === nothing ? nothing : AveLogCPM[sel],
                    trend_method, span, legacy_span=false, overall=false, trend=false, m0=m0)
        if !robust
            tagwise_dispersion[sel] = 0.1 .* 2 .^ out2.individual
        else
            # Genes with near-infinite prior df keep the trended dispersion
            keep = too_large isa Bool ? fill(!too_large, nsel) : .!too_large
            tagwise_dispersion[findall(sel)[keep]] = 0.1 .* 2 .^ out2.individual[keep]
        end
    end
    if robust
        temp_df, temp_n = prior_df, prior_n
        prior_df, prior_n = fill(Inf, ntags), fill(Inf, ntags)
        prior_df[sel] .= temp_df
        prior_n[sel] .= temp_n
    end

    return (common_dispersion=common_dispersion, trended_dispersion=trended_dispersion,
            tagwise_dispersion=tagwise_dispersion, span=span, prior_df=prior_df, prior_n=prior_n, design=X)
end

# ---------------------------------------------------------------------------
# Cox-Reid common dispersion (estimateGLMCommonDisp)

"""
    systematicSubset(n, order_by)

Indices of a systematic sample of about `n` items, stratified by `order_by`.
"""
function systematicSubset(n::Integer, order_by::AbstractVector{<:Real})
    ntotal = length(order_by)
    sampling_ratio = floor(Int, ntotal / n)
    sampling_ratio <= 1 && return collect(1:ntotal)
    i1 = floor(Int, sampling_ratio / 2) + 1
    return r_order(order_by)[i1:sampling_ratio:ntotal]
end

"""
    dispCoxReid(y; design=nothing, offset=nothing, weights=nothing, AveLogCPM=nothing,
                interval=(0, 4), tol=1e-5, min_row_sum=5, subset=10000)

Common dispersion maximizing the summed Cox-Reid adjusted profile
likelihood, by Brent's method on the fourth root of the dispersion.
Genes with fewer than `min_row_sum` counts are dropped and, with more than
`2 * subset` genes, a systematic subset by `AveLogCPM` is used.
"""
function dispCoxReid(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, weights=nothing, AveLogCPM=nothing,
                     interval=(0, 4), tol::Real=1e-5, min_row_sum::Real=5, subset=10000)
    Y = Matrix{Float64}(y)
    nr, nc = size(Y)
    X = design === nothing ? ones(nc, 1) : Matrix{Float64}(design)
    offset === nothing && (offset = log.(colsums(Y)))
    O = Matrix(expand(offset, nr, nc; byrow=true))
    minimum(interval) < 0 && throw(ArgumentError("please give a non-negative interval for the dispersion"))
    W = weights === nothing ? nothing : Matrix(expand(weights, nr, nc; byrow=true))

    small = rowsums(Y) .< min_row_sum
    if any(small)
        keep = .!small
        Y = Y[keep, :]; O = O[keep, :]
        W === nothing || (W = W[keep, :])
        AveLogCPM === nothing || (AveLogCPM = AveLogCPM[keep])
    end
    size(Y, 1) < 1 && throw(ArgumentError("no data rows with required number of counts"))

    if subset !== nothing && subset <= size(Y, 1) / 2
        AveLogCPM === nothing && (AveLogCPM = aveLogCPM(Y; offset=O, weights=W))
        i = systematicSubset(subset, AveLogCPM)
        Y = Y[i, :]; O = O[i, :]
        W === nothing || (W = W[i, :])
    end

    ne = nonEstimable(X)
    ne === nothing || throw(ArgumentError("Design matrix not of full rank. The following coefficients not estimable:\n" * join(ne, " ")))
    offsets = compress_offsets(Y; offset=O)
    w = compress_weights(Y, W)

    # minus the summed APL as a function of par = dispersion^(1/4)
    function neg_sum_apl(par)
        disp = expand(par * par * par * par, size(Y)...; byrow=false)
        fit = fit_glm(Y, offsets, disp, w, X, 250, 1e-6, nothing)
        apl = compute_apl(Y, fit.fitted_values, disp, w, X, true)
        s = 0.0
        for a in apl
            s += a
        end
        return -s
    end
    par = brent_fmin(neg_sum_apl, minimum(interval)^0.25, maximum(interval)^0.25, tol)
    return par * par * par * par
end

"""
    estimateGLMCommonDisp(y::DGEList; design=nothing, method="CoxReid", subset=10000, verbose=false)
    estimateGLMCommonDisp(counts; design=nothing, offset=nothing, method="CoxReid", subset=10000,
                          AveLogCPM=nothing, verbose=false, weights=nothing)

Common dispersion by Cox-Reid adjusted profile likelihood (`method =
"CoxReid"`, [`dispCoxReid`](@ref)), the Pearson statistic
([`dispPearson`](@ref)) or the deviance ([`dispDeviance`](@ref)). Further
keywords (such as `min_row_sum`) go to that function. The design defaults
to an intercept only. For a `DGEList`, returns a copy with
`common_dispersion` and `AveLogCPM` set.
"""
function estimateGLMCommonDisp(y::DGEList; design=nothing, method="CoxReid", subset=10000, verbose::Bool=false,
                               kwargs...)
    alc = aveLogCPM(y; dispersion=0.05)
    disp = estimateGLMCommonDisp(y.counts; design, offset=getOffset(y), method, subset, AveLogCPM=alc,
                                 verbose, weights=y.weights, kwargs...)
    out = copy(y)
    out.common_dispersion = disp
    out.AveLogCPM = aveLogCPM(out; dispersion=disp)
    return out
end

function estimateGLMCommonDisp(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, method="CoxReid",
                               subset=10000, AveLogCPM=nothing, verbose::Bool=false, weights=nothing, kwargs...)
    X = design === nothing ? ones(size(y, 2), 1) : Matrix{Float64}(design)
    if size(X, 2) >= size(y, 2)
        @warn "No residual df: setting dispersion to NA"
        return NaN
    end
    method = String(method)
    method in ("CoxReid", "Pearson", "deviance") ||
        throw(ArgumentError("method must be \"CoxReid\", \"Pearson\" or \"deviance\""))
    method != "CoxReid" && weights !== nothing && @warn "weights only supported by CoxReid method"
    offset === nothing && (offset = log.(colsums(y)))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(y; offset, weights))
    disp = method == "CoxReid" ? dispCoxReid(y; design=X, offset, subset, AveLogCPM, weights, kwargs...) :
           method == "Pearson" ? dispPearson(y; design=X, offset, subset, AveLogCPM, kwargs...) :
           dispDeviance(y; design=X, offset, subset, AveLogCPM, kwargs...)
    verbose && println("Disp = ", round(disp; digits=5), " , BCV = ", round(sqrt(disp); digits=4))
    return disp
end

# ---------------------------------------------------------------------------
# Tagwise dispersion by interpolation (estimateGLMTagwiseDisp)

"""
    dispCoxReidInterpolateTagwise(y, design; offset=nothing, dispersion, trend=true,
                                  AveLogCPM=nothing, min_row_sum=5, prior_df=10, span=0.3,
                                  grid_npts=11, grid_range=(-6, 6), weights=nothing)

Tagwise dispersions maximizing the Cox-Reid adjusted profile likelihood
smoothed towards a moving-average trend (or the overall mean), on a grid of
multiples `2^t` of the starting `dispersion`. Genes with fewer than
`min_row_sum` counts keep their starting dispersion.
"""
function dispCoxReidInterpolateTagwise(y::AbstractMatrix{<:Real}, design::AbstractMatrix{<:Real}; offset=nothing,
                                       dispersion, trend::Bool=true, AveLogCPM=nothing, min_row_sum::Real=5,
                                       prior_df::Real=10, span::Real=0.3, grid_npts::Integer=11,
                                       grid_range=(-6, 6), weights=nothing)
    Y = Matrix{Float64}(y)
    ntags, nlibs = size(Y)
    X = Matrix{Float64}(design)
    rqr(X).rank == size(X, 2) || throw(ArgumentError("design matrix must be full column rank"))
    ncoefs = size(X, 2)
    ncoefs >= nlibs && throw(ArgumentError("no residual degrees of freedom"))
    lib_size = nothing
    if offset === nothing
        lib_size = colsums(Y)
        offset = log.(lib_size)
    end
    O = Matrix(expand(offset, ntags, nlibs; byrow=true))
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(Y; lib_size))
    dispersion = length(dispersion) == 1 ? fill(Float64(only(dispersion)), ntags) : Float64.(dispersion)
    length(dispersion) == ntags || throw(DimensionMismatch("length of dispersion doesn't match nrow(y)"))
    W = weights === nothing ? nothing : Matrix(expand(weights, ntags, nlibs; byrow=true))

    # Small-count genes keep the input dispersion. (edgeR's recursive call
    # does not pass grid_range on, so the default is used there too.)
    i = rowsums(Y) .>= min_row_sum
    if !all(i)
        if any(i)
            dispersion[i] = dispCoxReidInterpolateTagwise(Y[i, :], X; offset=O[i, :], dispersion=dispersion[i],
                AveLogCPM=AveLogCPM[i], grid_npts, min_row_sum=0, prior_df, span, trend,
                weights=W === nothing ? nothing : W[i, :])
        end
        return dispersion
    end

    prior_n = prior_df / (nlibs - ncoefs)
    spline_pts = rseq(grid_range[1], grid_range[2], grid_npts)
    apl = zeros(ntags, grid_npts)
    for k in 1:grid_npts
        apl[:, k] = adjustedProfileLik(dispersion .* 2^spline_pts[k], Y, X, O; weights=W)
    end
    apl_smooth = if trend
        o = r_order(AveLogCPM)
        movingAverageByCol(apl[o, :]; width=floor(Int, span * ntags))[invperm(o), :]
    else
        repeat(reshape([rmean(view(apl, :, j)) for j in 1:grid_npts], 1, :), ntags, 1)
    end
    apl_smooth = (apl .+ prior_n .* apl_smooth) ./ (1 + prior_n)
    d = maximizeInterpolant(spline_pts, apl_smooth)
    return dispersion .* 2 .^ d
end

"""
    estimateGLMTagwiseDisp(y::DGEList; design=nothing, prior_df=10,
                           trend=(y.trended_dispersion !== nothing), span=nothing)
    estimateGLMTagwiseDisp(counts; design=nothing, offset=nothing, dispersion, prior_df=10,
                           trend=true, span=nothing, AveLogCPM=nothing, weights=nothing)

Tagwise dispersions by weighted Cox-Reid likelihood, squeezed towards the
trended (or common) dispersion with `prior_df` prior degrees of freedom
([`dispCoxReidInterpolateTagwise`](@ref)). The design defaults to an
intercept only, as in edgeR. For a `DGEList`, returns a copy with
`tagwise_dispersion`, `prior_df` and `span` set.
"""
function estimateGLMTagwiseDisp(y::DGEList; design=nothing, prior_df::Real=10,
                                trend::Bool=y.trended_dispersion !== nothing, span=nothing)
    dispersion = trend ? y.trended_dispersion : y.common_dispersion
    dispersion === nothing && throw(ArgumentError(trend ?
        "No trended_dispersion found in data object. Run estimateGLMTrendedDisp first." :
        "No common_dispersion found in data object. Run estimateGLMCommonDisp first."))
    out = copy(y)
    out.AveLogCPM === nothing && (out.AveLogCPM = aveLogCPM(y))
    ntags = size(y, 1)
    span === nothing && (span = ntags > 10 ? (10 / ntags)^0.23 : 1.0)
    out.span = span
    out.tagwise_dispersion = estimateGLMTagwiseDisp(y.counts; design, offset=getOffset(y), dispersion, trend,
                                                    span, prior_df, AveLogCPM=out.AveLogCPM, weights=y.weights)
    out.prior_df = Float64(prior_df)
    return out
end

function estimateGLMTagwiseDisp(y::AbstractMatrix{<:Real}; design=nothing, offset=nothing, dispersion,
                                prior_df::Real=10, trend::Bool=true, span=nothing, AveLogCPM=nothing, weights=nothing)
    ntags, nlibs = size(y)
    ntags == 0 && return Float64[]
    X = design === nothing ? ones(nlibs, 1) : Matrix{Float64}(design)
    if size(X, 2) >= nlibs
        @warn "No residual df: setting dispersion to NA"
        return fill(NaN, ntags)
    end
    offset === nothing && (offset = log.(colsums(y)))
    span === nothing && (span = ntags > 10 ? (10 / ntags)^0.23 : 1.0)
    AveLogCPM === nothing && (AveLogCPM = aveLogCPM(y; offset, weights))
    return dispCoxReidInterpolateTagwise(y, X; offset, dispersion, trend, prior_df, span, AveLogCPM, weights)
end

"""
    getPriorN(y; design=nothing, prior_df=20)

The prior weight `prior_n` that gives `prior_df` prior degrees of freedom:
`prior_df / (number of samples - number of coefficients)`, the coefficients
counted from `design` or, for a `DGEList`, from the group levels.
"""
function getPriorN(y; design=nothing, prior_df::Real=20)
    !(y isa DGEList) && design === nothing &&
        throw(ArgumentError("If y is not a DGEList object then a non-null design matrix must be provided."))
    npar = design === nothing ? length(levels(y.samples.group)) : size(design, 2)
    return prior_df / (size(y, 2) - npar)
end
