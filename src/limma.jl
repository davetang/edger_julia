# Port of limma 4.0.0's empirical Bayes variance moderation, used by
# edgeR's estimateDisp (and later glmQLFit): squeezeVar, fitFDist,
# fitFDistUnequalDF1 and .squeezeVar.
# Original author: Gordon Smyth (limma is GPL >= 2).
#
# Not yet ported: the robust estimators (fitFDistRobustly and the robust
# branch of fitFDistUnequalDF1).
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    squeezeVar(var, df; covariate=nothing, span=nothing, robust=false, legacy=nothing)

limma's `squeezeVar`: empirical Bayes moderation of genewise variances.
Fits a scaled F prior (with a trend in `covariate` if given) and returns
`(df_prior, var_prior, var_post)`. When the positive `df` are all equal (or
`legacy = true`) the method of moments of `fitFDist` is used; otherwise
`fitFDistUnequalDF1`'s maximum likelihood.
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
    robust && throw(ArgumentError("robust = true needs fitFDistRobustly, which is not ported yet"))
    if legacy
        fit = fitFDist(var, df; covariate)
        df_prior = fit.df2
    else
        fit = fitFDistUnequalDF1(var, df; covariate, span)
        df_prior = fit.df2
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
    fitFDistUnequalDF1(x, df1; covariate=nothing, span=nothing, prior_weights=nothing)

limma's `fitFDistUnequalDF1` (non-robust): maximum likelihood estimation of
a scaled F distribution when the first degrees of freedom differ between
observations, with a lowess trend in `covariate` if given. Returns
`(scale, df2)`.
"""
function fitFDistUnequalDF1(x::AbstractVector{<:Real}, df1; covariate=nothing, span=nothing, prior_weights=nothing)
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
    n_informative == 2 && (covariate = nothing)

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
    return (scale=s20, df2=2 * d2)
end
