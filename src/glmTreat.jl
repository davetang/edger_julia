# Port of edgeR 5.0.0 R/glmTreat.R: tests relative to a fold-change
# threshold (TREAT) for likelihood ratio and quasi-likelihood fits.
# Original authors: Yunshun Chen, Lizhong Chen and Gordon Smyth. Created
# 5 May 2014, last modified 17 Nov 2025.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# edgeR's .integratepnorm: the average of pnorm over [a, b]
_integratepnorm(a::Float64, b::Float64) =
    a == b ? rpnorm(a) : (b * rpnorm(b) + rdnorm(b) - (a * rpnorm(a) + rdnorm(a))) / (b - a)

"""
    glmTreat(glmfit; coef=size(glmfit.design, 2), contrast=nothing, lfc=log2(1.2),
             null="interval", legacy=false)

Test whether the log2 fold change of one coefficient (or contrast) exceeds
`lfc` in absolute value (edgeR's `glmTreat`). Works with fits from
[`glmFit`](@ref) (likelihood ratio tests) and [`glmQLFit`](@ref)
(quasi-likelihood F-tests). With `lfc = 0` this is [`glmLRT`](@ref) or
[`glmQLFTest`](@ref).

`null = "interval"` (the default) takes the null hypothesis to be a fold
change anywhere in `[-lfc, lfc]`; `"worst.case"` puts it at the boundary.
`legacy = true` gives the p-values of edgeR before version 4.

Returns a [`DGELRT`](@ref) whose table has `logFC` (and `unshrunk_logFC`
when the fit shrank fold changes), `logCPM` and `PValue`.
"""
function glmTreat(glmfit::DGEGLM; coef=size(glmfit.design, 2), contrast=nothing, lfc::Real=log2(1.2),
                  null::AbstractString="interval", legacy::Bool=false)
    lfc < 0 && throw(ArgumentError("lfc has to be non-negative"))
    isLRT = glmfit.df_prior === nothing
    if lfc == 0
        return isLRT ? glmLRT(glmfit; coef, contrast) : glmQLFTest(glmfit; coef, contrast)
    end
    shrunk = glmfit.prior_count != 0
    glmfit.counts === nothing && throw(ArgumentError("glmfit has no counts"))
    fit = copy(glmfit)
    fit.AveLogCPM === nothing && (fit.AveLogCPM = aveLogCPM(fit))
    ngenes, nlib = size(fit)
    design = fit.design
    size(design, 2) < 2 && throw(ArgumentError("Need at least two columns for design, usually the first is the intercept column"))

    if contrast !== nothing
        C = contrast isa AbstractVector ? reshape(Vector{Float64}(contrast), :, 1) : Matrix{Float64}(contrast)
        if size(C, 2) > 1
            @warn "Found more than one contrast vector in `contrast`. Using first column only."
            C = C[:, 1:1]
        end
        contrast = C
    end
    t = _coef_and_logfc(fit, design, coef, contrast)
    length(t.coef) == 1 || throw(ArgumentError("glmTreat tests a single coefficient or contrast"))
    k = only(t.coef)
    logFC = vec(t.logFC)
    unshrunk_logFC = shrunk ? vec(t.unshrunk) : copy(logFC)
    unshrunk_logFC[isnan.(unshrunk_logFC)] .= 0
    design = t.design
    design0 = design[:, setdiff(1:size(design, 2), k)]

    # Offsets with the tested coefficient fixed at +lfc and -lfc
    adj = lfc * log(2) .* design[:, k]
    offset_old = fit.offset
    off1 = [offset_old[i, j] + adj[j] for i in 1:ngenes, j in 1:nlib]
    off2 = [offset_old[i, j] - adj[j] for i in 1:ngenes, j in 1:nlib]
    dispersion = fit.average_ql_dispersion === nothing ? fit.dispersion : fit.dispersion ./ fit.average_ql_dispersion
    fit1 = glmFit(fit.counts; design=design0, offset=off1, weights=fit.weights, dispersion, prior_count=0)
    fit2 = glmFit(fit.counts; design=design0, offset=off2, weights=fit.weights, dispersion, prior_count=0)
    LRleft = max.(0, fit1.deviance .- fit.deviance)
    LRright = max.(0, fit2.deviance .- fit.deviance)

    poisson_bound = false
    if !isLRT
        if fit.df_residual_zeros === nothing
            df_residual = fit.df_residual_adj
        else
            df_residual = fit.df_residual_zeros
            poisson_bound = true
        end
        df_total = min.(fit.df_prior .+ df_residual, rsum(fit.df_residual))
        if legacy
            swap = LRleft .> LRright
            LRleft[swap], LRright[swap] = LRright[swap], LRleft[swap]
            z_left = zscoreT.(sqrt.(LRleft) ./ sqrt.(fit.s2_post), df_total)
            z_right = zscoreT.(sqrt.(LRright) ./ sqrt.(fit.s2_post), df_total)
            within = abs.(unshrunk_logFC) .<= lfc
            z_left = z_left .* (2 .* within .- 1)
            z_right = -z_right
        else
            p_left = rpf.(LRleft ./ fit.s2_post, 1, df_total; lower_tail=false)
            p_right = rpf.(LRright ./ fit.s2_post, 1, df_total; lower_tail=false)
            ind = sign.(unshrunk_logFC)
            z_left = ind .* sign.(unshrunk_logFC .- lfc) .* rqnorm.(p_left ./ 2)
            z_right = ind .* sign.(unshrunk_logFC .+ lfc) .* rqnorm.(p_right ./ 2)
        end
    else
        if legacy
            swap = LRleft .> LRright
            LRleft[swap], LRright[swap] = LRright[swap], LRleft[swap]
            within = abs.(unshrunk_logFC) .<= lfc
            z_left = sqrt.(LRleft) .* (2 .* within .- 1)
            z_right = -sqrt.(LRright)
        else
            ind = sign.(unshrunk_logFC)
            z_left = ind .* sign.(unshrunk_logFC .- lfc) .* (-sqrt.(LRleft))
            z_right = ind .* sign.(unshrunk_logFC .+ lfc) .* (-sqrt.(LRright))
        end
    end

    null in ("interval", "worst.case") || throw(ArgumentError("null must be \"interval\" or \"worst.case\""))
    if null == "interval"
        pvalue = 2 .* _integratepnorm.(z_right, z_left)
        if legacy
            c = 1.470402
            j = findall((-z_right .+ z_left) .> c)
            pvalue[j] = _integratepnorm.(z_right[j], z_right[j] .+ c) .+ _integratepnorm.(z_left[j] .- c, z_left[j])
        end
    else
        pvalue = rpnorm.(z_right) .+ rpnorm.(z_left)
    end

    # Not more significant than a test with Poisson variance
    if !isLRT && poisson_bound
        i = findall(isBelowPoissonBound(fit))
        if !isempty(i)
            pois = _poisson_refit(fit, i)
            pois_res = glmTreat(pois; coef=t.contrast === nothing ? coef : 1, contrast=t.contrast, lfc)
            pvalue[i] = max.(pvalue[i], pois_res.table.PValue)
        end
    end

    table = DataFrame(rownames=fit.rownames)
    if shrunk
        table.logFC = logFC
        table.unshrunk_logFC = unshrunk_logFC
    else
        table.logFC = unshrunk_logFC
    end
    table.logCPM = fit.AveLogCPM
    table.PValue = pvalue
    fit.counts = nothing
    return DGELRT(fit, table, t.comparison, nothing, nothing, Float64(lfc))
end
