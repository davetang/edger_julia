# Port of limma 4.0.0's empirical Bayes variance moderation, used by
# edgeR's estimateDisp and glmQLFit: squeezeVar, fitFDist, fitFDistRobustly,
# fitFDistUnequalDF1 and .squeezeVar; also contrastAsCoef and zscoreT, used
# by glmQLFTest and glmTreat, and statmod's gauss.quad.prob (uniform case).
# Original authors: Gordon Smyth, Belinda Phipson and Lizhong Chen (limma
# and statmod are GPL >= 2).
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    squeezeVar(var, df; covariate=nothing, span=nothing, robust=false,
               winsor_tail_p=(0.05, 0.1), legacy=nothing)

limma's `squeezeVar`: empirical Bayes moderation of genewise variances.
Fits a scaled F prior (with a trend in `covariate` if given) and returns
`(df_prior, var_prior, var_post)`. When the positive `df` are all equal (or
`legacy = true`) the method of moments of [`fitFDist`](@ref) is used (or
[`fitFDistRobustly`](@ref) when `robust`); otherwise the maximum likelihood
of [`fitFDistUnequalDF1`](@ref). With `robust = true`, outlier variances
get smaller prior degrees of freedom, so `df_prior` is a vector.
"""
function squeezeVar(var::AbstractVector{<:Real}, df; covariate=nothing, span=nothing, robust::Bool=false,
                    winsor_tail_p=(0.05, 0.1), legacy=nothing)
    n = length(var)
    n == 0 && throw(ArgumentError("var is empty"))
    n < 3 && return (df_prior=0.0, var_prior=var, var_post=var)
    var = Float64.(var)
    df isa AbstractVector && length(df) > 1 && (var[df .== 0] .= 0)
    span === nothing || (legacy = false)
    if legacy === nothing
        dfp = df isa Real ? (df > 0 ? [df] : Float64[]) : df[df .> 0]
        legacy = !isempty(dfp) && minimum(dfp) == maximum(dfp)
    end
    if legacy
        if robust
            fit = fitFDistRobustly(var, df; covariate, winsor_tail_p)
            df_prior = fit.df2_shrunk
        else
            fit = fitFDist(var, df; covariate)
            df_prior = fit.df2
        end
    else
        fit = fitFDistUnequalDF1(var, df; covariate, span, robust)
        df_prior = get(fit, :df2_shrunk, nothing)
        df_prior === nothing && (df_prior = fit.df2)
    end
    any(isnan, df_prior) && throw(ErrorException("Could not estimate prior df"))
    return (df_prior=df_prior, var_prior=fit.scale, var_post=_squeezeVar(var, df, fit.scale, df_prior))
end

# limma's .squeezeVar: posterior variances given the prior
function _squeezeVar(var, df, var_prior, df_prior)
    if isfinite(maximum(df_prior))
        return (df .* var .+ df_prior .* var_prior) ./ (df .+ df_prior)
    end
    n = length(var)
    var_post = length(var_prior) == n ? Float64.(collect(var_prior)) : fill(Float64(first(var_prior)), n)
    minimum(df_prior) > 1e100 && return var_post
    i = findall(isfinite, df_prior isa Real ? fill(df_prior, n) : df_prior)
    dfi = df isa Real ? df : df[i]
    dpi = df_prior isa Real ? df_prior : df_prior[i]
    var_post[i] = (dfi .* var[i] .+ dpi .* var_post[i]) ./ (dfi .+ dpi)
    return var_post
end

"""
    fitFDist(x, df1; covariate=nothing)

limma's `fitFDist`: moment estimation of a scaled F distribution for `x`
given first degrees of freedom `df1`, optionally with a natural spline
trend in `covariate`. Returns `(scale, df2)`.
"""
function fitFDist(x::AbstractVector{<:Real}, df1; covariate=nothing)
    n = length(x)
    n == 0 && return (scale=NaN, df2=NaN)
    n == 1 && return (scale=Float64(x[1]), df2=0.0)
    x = Float64.(x)
    if df1 isa Real
        (isfinite(df1) && df1 > 1e-15) || return (scale=NaN, df2=NaN)
        ok = trues(n)
    else
        length(df1) == n || throw(DimensionMismatch("x and df1 have different lengths"))
        df1 = Float64.(df1)
        ok = isfinite.(df1) .& (df1 .> 1e-15)
    end
    if covariate !== nothing
        length(covariate) == n || throw(DimensionMismatch("x and covariate must be of same length"))
        covariate = Float64.(covariate)
        any(isnan, covariate) && throw(ArgumentError("NA covariate values not allowed"))
        isfin = isfinite.(covariate)
        if !all(isfin)
            if any(isfin)
                lo, hi = extrema(covariate[isfin])
                covariate[covariate .== -Inf] .= lo - 1
                covariate[covariate .== Inf] .= hi + 1
            else
                covariate = sign.(covariate)
            end
        end
    end
    ok .&= isfinite.(x) .& (x .> -1e-15)
    nok = count(ok)
    nok == 1 && return (scale=only(x[ok]), df2=0.0)
    notallok = nok < n
    covariate_notok = nothing
    if notallok
        x = x[ok]
        df1 isa Real || (df1 = df1[ok])
        if covariate !== nothing
            covariate_notok = covariate[.!ok]
            covariate = covariate[ok]
        end
    end
    if covariate !== nothing
        splinedf = 1 + (nok >= 3) + (nok >= 6) + (nok >= 30)
        splinedf = min(splinedf, length(unique(covariate)))
        if splinedf < 2
            out = fitFDist(x, df1)
            return (scale=fill(out.scale, n), df2=out.df2)
        end
    end
    x = max.(x, 0)
    m = rmedian(x)
    if m == 0
        @warn "More than half of residual variances are exactly zero: eBayes unreliable"
        m = 1.0
    elseif any(==(0), x)
        @warn "Zero sample variances detected, have been offset away from zero"
    end
    x = max.(x, 1e-5 * m)
    z = log.(x)
    e = z .+ logmdigamma.(df1 ./ 2)
    if covariate === nothing
        emean = rmean(e)
        evar = rsum((e .- emean) .^ 2) / (nok - 1)
    else
        basis = ns(covariate; df=splinedf, intercept=true)
        fit = lm_fit(basis.basis, e)
        if notallok
            emean = zeros(n)
            emean[ok] = fit.fitted_values
            emean[.!ok] = predict_ns(basis, covariate_notok) * fit.coefficients
        else
            emean = fit.fitted_values
        end
        evar = rmean(fit.effects[fit.rank+1:end] .^ 2)
    end
    evar -= rmean(trigamma.(df1 isa Real ? [df1 / 2] : df1 ./ 2))
    if evar > 0
        df2 = 2 * trigammaInverse(evar)
        s20 = exp.(emean .- logmdigamma(df2 / 2))
    else
        df2 = Inf
        s20 = covariate === nothing ? rmean(x) : exp.(emean)
    end
    return (scale=s20, df2=df2)
end

"""
    fitFDistUnequalDF1(x, df1; covariate=nothing, span=nothing, robust=false, prior_weights=nothing)

limma's `fitFDistUnequalDF1`: maximum likelihood estimation of a scaled F
distribution when the first degrees of freedom differ between observations,
with a lowess trend in `covariate` if given. Returns `(scale, df2)`. With
`robust = true`, outliers are down-weighted (by their FDR as outliers) and,
if there are large outliers, `df2_outlier` and per-observation `df2_shrunk`
are returned too.
"""
function fitFDistUnequalDF1(x::AbstractVector{<:Real}, df1; covariate=nothing, span=nothing, robust::Bool=false,
                            prior_weights=nothing)
    n = length(x)
    df1 isa Real || length(df1) == n || throw(DimensionMismatch("x and df1 are different lengths"))
    x = Float64.(x)
    df1 = df1 isa Real ? fill(Float64(df1), n) : Float64.(df1)
    any(isnan, df1) && throw(ArgumentError("NA df1 values"))
    covariate === nothing || length(covariate) == n || throw(DimensionMismatch("x and covariate are different lengths"))
    pw = prior_weights === nothing ? nothing : Float64.(prior_weights)
    if any(isnan, x)
        i = isnan.(x)
        pw === nothing ? (pw = Float64.(.!i)) : (pw[i] .= 0)
        x[i] .= 0
    end
    if minimum(df1) < 0.01
        i = df1 .< 0.01
        pw === nothing ? (pw = Float64.(.!i)) : (pw[i] .= 0)
        df1[i] .= 1
    end
    informative = x .> 0
    pw === nothing || (informative[pw .== 0] .= false)
    n_informative = count(informative)
    n_informative < 2 && return (scale=NaN, df2=NaN)
    if n_informative == 2
        covariate = nothing
        robust = false
        pw = nothing
    end

    m = rmedian(x[informative])
    xpos = max.(x, 1e-12 * m)
    z = log.(xpos)
    d1 = df1 ./ 2
    e = z .+ logmdigamma.(d1)
    w = 1 ./ trigamma.(d1)
    pw === nothing || (w = w .* pw)
    emean = if covariate === nothing
        rsum(w .* e) / rsum(w)
    else
        span === nothing && (span = chooseLowessSpan(n; small_n=500))
        loessFit(e, covariate; weights=w ./ rquantile(w, 0.75), min_weight=1e-8, max_weight=100,
                 span, iterations=1)
    end

    d1x = d1 .* xpos
    function minusTwiceLogLik(par)
        d2 = par / (1 - par)
        d2s20 = d2 .* exp.(emean .- logmdigamma(d2))
        terms = -(d1 .+ d2) .* log1p.(d1x ./ d2s20) .- d1 .* log.(d2s20) .+ loggamma.(d1 .+ d2) .- loggamma(d2)
        pw === nothing || (terms = pw .* terms)
        return -2 * rsum(terms)
    end
    par = roptimize(minusTwiceLogLik, 1 / 2, 0.9998)
    d2 = par / (1 - par)
    s20 = exp.(emean .- logmdigamma(d2))
    robust || return (scale=s20, df2=2 * d2)

    # Two-sided outliers by FDR; the FDR is roughly the probability of not
    # being an outlier
    df2 = 2 * d2
    FStat = x ./ s20
    RightP = rpf.(FStat, df1, df2; lower_tail=false)
    LeftP = 1 .- RightP
    if minimum(LeftP) < 0.001
        i = LeftP .< 0.001
        LeftP[i] = rpf.(FStat[i], df1[i], df2)
    end
    TwoSidedP = 2 .* min.(LeftP, RightP)
    FDR = p_adjust(TwoSidedP; method="BH")
    FDR[FDR .> 0.3] .= 1
    minimum(FDR) == 1 && return (scale=s20, df2=df2)

    # Refit with the FDR as prior weights
    outpw = fitFDistUnequalDF1(x, df1; covariate, robust=false, prior_weights=FDR)
    s20 = outpw.scale
    df2 = outpw.df2

    # Right outliers, qqplot style
    r = rank_average(FStat)
    UniformP = (n .- r .+ 0.5) ./ n
    ProbNotOutlier = min.(RightP ./ UniformP, 1)
    minimum(ProbNotOutlier) == 1 && return outpw

    # Posterior df for right outliers: df2_outlier makes the largest F the
    # median of its distribution
    i = argmin(RightP)
    minRightP = RightP[i]
    if minRightP == 0
        df2_outlier = 0.0
        df2_shrunk = ProbNotOutlier .* df2
    else
        df2_outlier = log(0.5) / log(minRightP) * df2
        NewLogRightP = rpf(FStat[i], df1[i], df2_outlier; lower_tail=false, log_p=true)
        df2_outlier = log(0.5) / NewLogRightP * df2_outlier
        df2_shrunk = ProbNotOutlier .* df2 .+ (1 .- ProbNotOutlier) .* df2_outlier
    end
    df2_shrunk = _monotone_df2(df2_shrunk, RightP)
    return (scale=s20, df2=df2, df2_outlier=df2_outlier, df2_shrunk=df2_shrunk)
end

# Force df2_shrunk to be monotonic in the tail probability (limma's
# fitFDistRobustly and fitFDistUnequalDF1)
function _monotone_df2(df2_shrunk::Vector{Float64}, tailp::Vector{Float64})
    n = length(df2_shrunk)
    o = r_order(tailp)
    ordered = df2_shrunk[o]
    m = rcumsum(ordered) ./ (1:n)
    imin = argmin(m)
    ordered[1:imin] .= m[imin]
    out = similar(df2_shrunk)
    out[o] = accumulate(max, ordered)
    return out
end

# ---------------------------------------------------------------------------
# fitFDistRobustly and its helpers

"""
    gauss_quad_prob_uniform(n)

statmod's `gauss.quad.prob(n, dist = "uniform")`: nodes and weights of
`n`-point Gaussian quadrature for the uniform distribution on [0, 1]
(Golub-Welsch, from the Legendre Jacobi matrix).
"""
function gauss_quad_prob_uniform(n::Integer)
    n == 1 && return (nodes=[0.5], weights=[1.0])
    i1 = 1:n-1
    b = i1 ./ sqrt.(4 .* i1 .^ 2 .- 1)
    E = eigen(SymTridiagonal(zeros(n), Float64.(b)))
    x = E.values
    w = E.vectors[1, :] .^ 2
    return (nodes=0.0 .+ (1.0 - 0.0) .* (x .+ 1) ./ 2, weights=w)
end

# R's mean(x, trim = trim)
function _trimmed_mean(x::AbstractVector{Float64}, trim::Real)
    n = length(x)
    any(isnan, x) && return NaN
    trim >= 0.5 && return rmedian(x)
    if trim > 0 && n > 0
        lo = floor(Int, n * trim) + 1
        hi = n + 1 - lo
        x = sort(x)[lo:hi]
    end
    return rmean(x)
end

# R's approx(x, y, xout, rule = 2, ties = mean), linear interpolation
function _approx_rule2_mean(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}, xout::AbstractVector{<:Real})
    keep = .!(isnan.(x) .| isnan.(y))
    x, y = Float64.(x[keep]), Float64.(y[keep])
    o = r_order(x)
    x, y = x[o], y[o]
    ux, uy = Float64[], Float64[]
    i = 1
    while i <= length(x)
        j = i
        while j < length(x) && x[j+1] == x[i]
            j += 1
        end
        push!(ux, x[i])
        push!(uy, j == i ? y[i] : rmean(y[i:j]))
        i = j + 1
    end
    nx = length(ux)
    nx < 2 && throw(ArgumentError("need at least two non-NA values to interpolate"))
    return map(xout) do v
        isnan(v) && return NaN
        v < ux[1] && return uy[1]
        v > ux[nx] && return uy[nx]
        i, j = 1, nx
        while i < j - 1
            ij = (i + j) ÷ 2
            if v < ux[ij]
                j = ij
            else
                i = ij
            end
        end
        v == ux[j] && return uy[j]
        v == ux[i] && return uy[i]
        return uy[i] + (uy[j] - uy[i]) * ((v - ux[i]) / (ux[j] - ux[i]))
    end
end

# Mean and variance of the log of a Winsorized F(df1, df2) variable, by
# Gaussian quadrature (fitFDistRobustly's winsorizedMoments)
function _winsorized_moments(g, df1, df2, wtp)
    fq = [rqf(wtp[1], df1, df2), rqf(1 - wtp[2], df1, df2)]
    zq = log.(fq)
    q = fq ./ (1 .+ fq)
    nodes = q[1] .+ (q[2] - q[1]) .* g.nodes
    fnodes = nodes ./ (1 .- nodes)
    znodes = log.(fnodes)
    f = rdf.(fnodes, df1, df2) ./ (1 .- nodes) .^ 2
    q21 = q[2] - q[1]
    m = q21 * rsum(g.weights .* f .* znodes) + rsum(zq .* wtp)
    v = q21 * rsum(g.weights .* f .* (znodes .- m) .^ 2) + rsum((zq .- m) .^ 2 .* wtp)
    return (mean=m, var=v)
end

"""
    fitFDistRobustly(x, df1; covariate=nothing, winsor_tail_p=(0.05, 0.1))

limma's `fitFDistRobustly`: robust estimation of a scaled F distribution
from the moments of Winsorized log-variances, with a lowess trend in
`covariate` if given. Returns `(scale, df2, df2_shrunk, ...)`, where
`df2_shrunk` gives outlying observations smaller prior degrees of freedom.
"""
function fitFDistRobustly(x::AbstractVector{<:Real}, df1; covariate=nothing, winsor_tail_p=(0.05, 0.1))
    n = length(x)
    n < 2 && return (scale=NaN, df2=NaN, df2_shrunk=NaN)
    n == 2 && return fitFDist(x, df1; covariate)
    df1 isa Real || length(df1) == n || throw(DimensionMismatch("x and df1 are different lengths"))
    if covariate !== nothing
        length(covariate) == n || throw(DimensionMismatch("x and covariate are different lengths"))
        all(isfinite, covariate) || throw(ArgumentError("covariate contains NA or infinite values"))
        covariate = Float64.(covariate)
    end
    x = Float64.(x)
    df1v = df1 isa Real ? fill(Float64(df1), n) : Float64.(df1)

    # Non-informative cases: fit to the rest
    ok = .!isnan.(x) .& isfinite.(df1v) .& (df1v .> 1e-6)
    if !all(ok)
        fit = fitFDistRobustly(x[ok], df1 isa Real ? df1 : df1v[ok];
                               covariate=covariate === nothing ? nothing : covariate[ok], winsor_tail_p)
        df2_shrunk = copy(x)
        df2_shrunk[ok] = fit.df2_shrunk
        df2_shrunk[.!ok] .= fit.df2
        if covariate === nothing
            scale = fit.scale
        else
            scale = zeros(n)
            scale[ok] = fit.scale
            scale[.!ok] = exp.(_approx_rule2_mean(covariate[ok], log.(fit.scale), covariate[.!ok]))
        end
        return (scale=scale, df2=fit.df2, df2_shrunk=df2_shrunk)
    end

    # Avoid zero or negative x
    m = rmedian(x)
    m <= 0 && throw(ArgumentError("Variances are mostly <= 0"))
    x[x .< m * 1e-12] .= m * 1e-12

    NonRobust = fitFDist(x, df1; covariate)
    wtp = (Float64(winsor_tail_p[1]), Float64(winsor_tail_p[end]))
    prob = (wtp[1], 1 - wtp[2])
    all(<(1 / n), wtp) && return (scale=NonRobust.scale, df2=NonRobust.df2, df2_shrunk=fill(NonRobust.df2, n))

    # Transform x to constant df1
    if df1 isa Real
        d1 = Float64(df1)
    else
        df1max = maximum(df1v)
        i = df1v .< (df1max - 1e-14)
        if any(i)
            s = covariate === nothing ? NonRobust.scale : NonRobust.scale[i]
            f = x[i] ./ s
            df2 = NonRobust.df2
            pupper = rpf.(f, df1v[i], df2; lower_tail=false, log_p=true)
            plower = rpf.(f, df1v[i], df2; lower_tail=true, log_p=true)
            up = pupper .< plower
            f[up] = rqf.(pupper[up], df1max, df2; lower_tail=false, log_p=true)
            f[.!up] = rqf.(plower[.!up], df1max, df2; lower_tail=true, log_p=true)
            x[i] = f .* s
            d1 = df1max
        else
            d1 = df1v[1]
        end
    end

    # Work with log(F), demeaned or detrended
    z = log.(x)
    if covariate === nothing
        ztrend = _trimmed_mean(z, wtp[2])
        zresid = z .- ztrend
    else
        ztrend = loessFit(z, covariate; span=0.4)
        zresid = z .- ztrend
    end

    # Moments of Winsorized residuals
    zrq = (rquantile(zresid, prob[1]), rquantile(zresid, prob[2]))
    zwins = min.(max.(zresid, zrq[1]), zrq[2])
    zwmean = rmean(zwins)
    zwvar = rmean((zwins .- zwmean) .^ 2) * n / (n - 1)

    g = gauss_quad_prob_uniform(128)
    linkfun(v) = v / (1 + v)
    linkinv(v) = v / (1 - v)

    # Try df2 = Inf
    mom = _winsorized_moments(g, d1, Inf, wtp)
    funvalInf = log(zwvar / mom.var)
    if funvalInf <= 0
        df2 = Inf
        ztrendcorrected = ztrend .+ zwmean .- mom.mean
        s20 = exp.(ztrendcorrected)
        Fstat = exp.(z .- ztrendcorrected)
        TailP = rpchisq.(Fstat .* d1, d1; lower_tail=false)
        r = rank_average(Fstat)
        EmpiricalTailProb = (n .- r .+ 0.5) ./ n
        ProbNotOutlier = min.(TailP ./ EmpiricalTailProb, 1)
        df_pooled = n * d1
        df2_shrunk = fill(df2, n)
        O = ProbNotOutlier .< 1
        if any(O)
            df2_shrunk[O] = ProbNotOutlier[O] .* df_pooled
            o = r_order(TailP)
            df2_shrunk[o] = accumulate(max, df2_shrunk[o])
        end
        return (scale=s20, df2=df2, tail_p_value=TailP, df2_shrunk=df2_shrunk)
    end

    # Estimate df2 by matching the variance of zwins
    fun(v) = log(zwvar / _winsorized_moments(g, d1, linkinv(v), wtp).var)
    isinf(NonRobust.df2) && return (scale=NonRobust.scale, df2=NonRobust.df2, df2_shrunk=fill(NonRobust.df2, n))
    rbx = linkfun(NonRobust.df2)
    funvalLow = fun(rbx)
    if funvalLow >= 0
        df2 = NonRobust.df2
    else
        u = uniroot(fun, rbx, 1.0; tol=1e-8, f_lower=funvalLow, f_upper=funvalInf)
        df2 = linkinv(u.root)
    end

    # Correct the trend for bias
    mom = _winsorized_moments(g, d1, df2, wtp)
    ztrendcorrected = ztrend .+ zwmean .- mom.mean
    s20 = exp.(ztrendcorrected)

    # Posterior df for outliers
    zresid = z .- ztrendcorrected
    Fstat = exp.(zresid)
    LogTailP = rpf.(Fstat, d1, df2; lower_tail=false, log_p=true)
    TailP = exp.(LogTailP)
    r = rank_average(Fstat)
    LogEmpiricalTailProb = log.(n .- r .+ 0.5) .- log(n)
    LogProbNotOutlier = min.(LogTailP .- LogEmpiricalTailProb, 0)
    ProbNotOutlier = exp.(LogProbNotOutlier)
    ProbOutlier = -expm1.(LogProbNotOutlier)
    if any(<(0), LogProbNotOutlier)
        minLogTailP = minimum(LogTailP)
        if minLogTailP == -Inf
            df2_outlier = 0.0
            df2_shrunk = ProbNotOutlier .* df2
        else
            df2_outlier = log(0.5) / minLogTailP * df2
            NewLogTailP = rpf(maximum(Fstat), d1, df2_outlier; lower_tail=false, log_p=true)
            df2_outlier = log(0.5) / NewLogTailP * df2_outlier
            df2_shrunk = ProbNotOutlier .* df2 .+ ProbOutlier .* df2_outlier
        end
        df2_shrunk = _monotone_df2(df2_shrunk, LogTailP)
    else
        df2_outlier = df2
        df2_shrunk = fill(df2, n)
    end
    return (scale=s20, df2=df2, tail_p_value=TailP, prob_outlier=ProbOutlier, df2_outlier=df2_outlier,
            df2_shrunk=df2_shrunk)
end

# ---------------------------------------------------------------------------
# contrastAsCoef and zscoreT

"""
    contrastAsCoef(design, contrast; first=true)

limma's `contrastAsCoef`: reparametrize a design matrix so that the
contrasts (columns of `contrast`) become its first coefficients (its last if
`first = false`). Returns `(design, coef, qr)`; `coef` indexes the contrast
coefficients.
"""
function contrastAsCoef(design::AbstractMatrix{<:Real}, contrast; first::Bool=true)
    X = Matrix{Float64}(design)
    C = contrast isa AbstractVector ? reshape(Vector{Float64}(contrast), :, 1) : Matrix{Float64}(contrast)
    size(X, 2) == size(C, 1) || throw(DimensionMismatch("Length of contrast doesn't match ncol(design)"))
    q = rqr(C)
    ncontrasts = q.rank
    ncontrasts == 0 && throw(ArgumentError("contrast is all zero"))
    coef = collect(1:ncontrasts)
    designT = qr_qty(q, Matrix(X'))
    # backsolve(QRc$qr, designT, k = ncontrasts), as BLAS dtrsm does it
    R = q.qr
    for j in axes(designT, 2), k in ncontrasts:-1:1
        designT[k, j] == 0 && continue
        designT[k, j] /= R[k, k]
        for i in 1:k-1
            designT[i, j] -= designT[k, j] * R[i, k]
        end
    end
    D = Matrix(designT')
    if !first
        nc = size(D, 2)
        D = hcat(D[:, ncontrasts+1:end], D[:, 1:ncontrasts])
        coef = reverse(nc .- coef .+ 1)
    end
    return (design=D, coef=coef, qr=q)
end

"""
    zscoreT(x, df)

limma's `zscoreT` (exact quantile method): z-scores with the same tail
probabilities as `x` under a t distribution on `df` degrees of freedom.
"""
zscoreT(x::Real, df::Real) =
    rqnorm(rpt(abs(x), df; lower_tail=false, log_p=true); lower_tail=false, log_p=true) * sign(x)
