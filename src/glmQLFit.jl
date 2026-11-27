# Port of edgeR 5.0.0's quasi-likelihood pipeline: glmQLFit and glmQLFTest
# (R/glmQLFTest.R), with the C code behind them: the adjusted deviances and
# average QL dispersion (src/ql_glm.c), the top-gene Cox-Reid dispersion
# (src/coxreid.c), the F-test with TREAT/UPSHOT p-values (src/ftest.c) and
# the Poisson bound check (check_poi_bound in src/glm.c).
# Original authors: Yunshun Chen, Aaron Lun, Lizhong Chen, Davis McCarthy
# and Gordon Smyth. glmQLFit last modified 21 Nov 2026; glmQLFTest 18 Nov
# 2025.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# Adjusted deviances (ql_glm.c)

const _QL_THRESHOLD_ZERO = 1e-4

# edgeR's qr_hat: hat values of the n × p matrix x (overwritten), from
# LINPACK dqrdc2 (tolerance 1e-7) and dqrqy on the first `rank` unit vectors
function _qr_hat!(hat::Vector{Float64}, x::Matrix{Float64})
    q = rqr(x; tol=1e-7)
    n = size(x, 1)
    k = q.rank
    E = zeros(n, k)
    for i in 1:k
        E[i, i] = 1.0
    end
    Q = qr_qy(q, E)
    for i in 1:n
        h = 0.0
        for j in 1:k
            h += Q[i, j] * Q[i, j]
        end
        hat[i] = h
    end
    return hat
end

"""
    compute_adjust_vec(y, mu, design, disp, prior, weights) -> (df, deviance, s2)

edgeR's `compute_adjust_vec` (`ql_adjust_vec` for the negative binomial):
each gene's residual deviance and degrees of freedom adjusted for bias and
variance by the Chebyshev weights, given the average QL dispersion `prior`,
and the resulting QL dispersion estimates.
"""
function compute_adjust_vec(y::AbstractMatrix, mu::AbstractMatrix, design::Matrix{Float64},
                            disp::AbstractMatrix, prior::Float64, weights::AbstractMatrix)
    ntag, nlib = size(y)
    ncoef = size(design, 2)
    df, dev, s2 = zeros(ntag), zeros(ntag), zeros(ntag)
    foreach_chunk(ntag) do rows
        yr, ur, dr, wr, z, hat = (zeros(nlib) for _ in 1:6)
        xw = Matrix{Float64}(undef, nlib, ncoef)
        for tag in rows
            getrow!(yr, y, tag); getrow!(ur, mu, tag); getrow!(dr, disp, tag); getrow!(wr, weights, tag)
            for lib in 1:nlib
                z[lib] = sqrt(ur[lib] * wr[lib] / (1 + (ur[lib] * dr[lib] / prior)))
            end
            for c in 1:ncoef, lib in 1:nlib
                xw[lib, c] = design[lib, c] * z[lib]
            end
            _qr_hat!(hat, xw)
            d = 0.0
            f = 0.0
            for lib in 1:nlib
                alpha, kappa = compute_weight_negbin(ur[lib], dr[lib], prior / wr[lib])
                ud = unit_nb_deviance(yr[lib], ur[lib], dr[lib] * wr[lib] / prior)
                hd = 1.0 - hat[lib]
                if hd < _QL_THRESHOLD_ZERO
                    ud = 0.0
                    hd = 0.0
                end
                d += (ud * alpha) * wr[lib]
                f += hd * kappa
            end
            dev[tag] = d
            df[tag] = f
            s2[tag] = f < _QL_THRESHOLD_ZERO ? 0.0 : d / f
        end
    end
    return (df=df, deviance=dev, s2=s2)
end

# edgeR's compute_prior: the 90% quantile of a lowess trend (span 0.5, three
# robustness iterations) of the quarter-root QL dispersions against
# abundance, floored at 1, to the fourth power
function compute_prior(ag::AbstractVector{Float64}, s2::Vector{Float64}, df::Vector{Float64})
    sel = df .> 1e-8
    xx = ag[sel]
    yy = sqrt.(sqrt.(s2[sel]))
    k = length(xx)
    if k > 1
        idx = collect(1:k)
        rsort_with_index!(xx, idx)
        delta = 0.01 * (xx[k] - xx[1])
        ans = sort(clowess(xx, yy[idx], 0.5, 3, delta))
        m = (k - 1) * 0.9
        lo = trunc(Int, m)
        h = m - lo
        p = (1 - h) * ans[lo+1] + h * ans[lo+2]
    else
        p = k == 1 ? yy[1] : 0.0
    end
    p < 1.0 && (p = 1.0)
    return p * p * p * p
end

"""
    compute_ave_qd(y, mu, design, disp, AveLogCPM, weights)

edgeR's `compute_ave_qd` (`update_prior`): the average quasi-likelihood
dispersion, from two updates starting at 1.
"""
function compute_ave_qd(y, mu, design, disp, ag, weights)
    prior = 1.0
    for _ in 1:2
        out = compute_adjust_vec(y, mu, design, disp, prior, weights)
        prior = compute_prior(ag, out.s2, out.df)
    end
    return prior
end

# ---------------------------------------------------------------------------
# Common dispersion from the most abundant genes (coxreid.c)

"""
    coxreid_disp_top(y, offsets, weights, design, AveLogCPM; lower=0, upper=sqrt(2), tol=1e-5, adjust=true)

edgeR's `coxreid_disp_top_opt`: the Cox-Reid common dispersion of the most
abundant genes (the top `chooseLowessSpan(ngenes * sqrt(df), 20, 0.02)`
fraction), maximized by Brent's method over `dispersion^0.25` in
`[lower, upper]`. Unlike `dispCoxReid` there is no row-sum filter or
subsetting, and the adjusted profile likelihoods are summed in plain double
precision.
"""
function coxreid_disp_top(y::AbstractMatrix, offsets::AbstractMatrix, weights::AbstractMatrix,
                          design::Matrix{Float64}, ave::AbstractVector{<:Real};
                          lower::Real=0, upper::Real=sqrt(2), tol::Real=1e-5, adjust::Bool=true)
    ngenes, nlib = size(y)
    ncoef = size(design, 2)
    df_residual = nlib - ncoef
    top_prop = min(0.02 + 0.98 * (20.0 / (Float64(ngenes) * sqrt(Float64(df_residual))))^(1.0 / 3.0), 1.0)
    ntop = clamp(ceil(Int, top_prop * ngenes), 1, ngenes)
    rows = r_order(Float64.(ave); decreasing=true)[1:ntop]
    ysub = Matrix{Float64}(y[rows, :])
    osub = expand(Matrix(offsets[rows, :]), ntop, nlib; byrow=true)
    wsub = expand(Matrix(weights[rows, :]), ntop, nlib; byrow=true)
    function neg_sum_apl(par)
        d = par * par * par * par
        disp = expand(d, ntop, nlib; byrow=false)
        fit = fit_glm(ysub, osub, disp, wsub, design, 250, 1e-6, nothing)
        apl = compute_apl(ysub, fit.fitted_values, disp, wsub, design, adjust)
        s = 0.0
        for a in apl
            s += a
        end
        return -s
    end
    par = brent_fmin(neg_sum_apl, Float64(lower), Float64(upper), Float64(tol))
    return par * par * par * par
end

# ---------------------------------------------------------------------------
# glmQLFit

"""
    glmQLFit(y::DGEList; design=nothing, dispersion=nothing, abundance_trend=true,
             covariate_trend=nothing, robust=false, winsor_tail_p=(0.05, 0.1), legacy=false)
    glmQLFit(counts; design=nothing, dispersion=nothing, offset=nothing, lib_size=nothing,
             weights=nothing, abundance_trend=true, AveLogCPM=nothing, covariate_trend=nothing,
             robust=false, winsor_tail_p=(0.05, 0.1), legacy=false)

Fit negative binomial GLMs and estimate quasi-likelihood (QL) dispersions
with empirical Bayes moderation (edgeR's `glmQLFit`). Returns a
[`DGEGLM`](@ref) with `df_prior`, `s2_post` and `s2_prior` set, ready for
[`glmQLFTest`](@ref).

- By default (`legacy = false`) the NB dispersion, if not given, is a
  Cox-Reid common dispersion of the most abundant genes; deviances and
  residual degrees of freedom are adjusted for bias, and the NB dispersion
  is scaled by the average QL dispersion (`average_ql_dispersion`).
- With `legacy = true`, the NB dispersions (by default from `y`, as set by
  [`estimateDisp`](@ref)) are used as they are and residual degrees of
  freedom are only reduced for fitted values at zero, as before edgeR 4.
- The QL dispersions are squeezed towards a trend in `AveLogCPM`
  (`abundance_trend`), or in `covariate_trend` if given, or towards a
  constant; `robust = true` protects against outliers.
- `design` defaults as for [`glmFit`](@ref).
"""
function glmQLFit(y::DGEList; design=nothing, dispersion=nothing, abundance_trend::Bool=true,
                  covariate_trend=nothing, robust::Bool=false, winsor_tail_p=(0.05, 0.1), legacy::Bool=false)
    if design === nothing
        g = droplevels!(categorical(collect(y.samples.group)))
        if length(levels(g)) > 1
            X, names = group_design(g)
            design = DataFrame(X, names)
        end
    end
    alc = y.AveLogCPM === nothing ? aveLogCPM(y) : y.AveLogCPM
    if dispersion === nothing && legacy
        dispersion = y.trended_dispersion === nothing ? y.common_dispersion : y.trended_dispersion
        dispersion === nothing && throw(ArgumentError("No dispersion values found in DGEList object."))
    end
    fit = glmQLFit(y.counts; design, dispersion, offset=getOffset(y), weights=y.weights, abundance_trend,
                   AveLogCPM=alc, covariate_trend, robust, winsor_tail_p, legacy,
                   rownames=y.rownames, colnames=y.colnames)
    fit.samples = y.samples
    fit.genes = y.genes
    fit.AveLogCPM = alc
    return fit
end

function glmQLFit(y::AbstractMatrix{<:Real}; design=nothing, dispersion=nothing, offset=nothing, lib_size=nothing,
                  weights=nothing, abundance_trend::Bool=true, AveLogCPM=nothing, covariate_trend=nothing,
                  robust::Bool=false, winsor_tail_p=(0.05, 0.1), legacy::Bool=false,
                  rownames=nothing, colnames=nothing)
    ntag, nlib = size(y)
    if design === nothing
        design = DataFrame(Intercept=ones(nlib))
    end
    X, _ = _design(design)
    AveLogCPM === nothing &&
        (AveLogCPM = aveLogCPM(y; offset, lib_size, weights, dispersion=dispersion === nothing ? 0.05 : dispersion))
    w = compress_weights(y, weights)
    offsets = compress_offsets(y; offset, lib_size)
    AveLogCPM2 = Float64.(AveLogCPM)

    # Covariate for the trended prior of the QL dispersions
    covariate = covariate_trend !== nothing ? Float64.(covariate_trend) : abundance_trend ? AveLogCPM2 : nothing

    if legacy
        dispersion === nothing && throw(ArgumentError("No dispersion values provided."))
        fit = glmFit(y; design, dispersion, offset=offsets, weights, rownames, colnames)
        zerofit = (fit.fitted_values .< 1e-4) .& (fit.counts .< 1e-4)
        df_residual = residDF(zerofit, fit.design)
        fit.df_residual_zeros = df_residual
        s2 = fit.deviance ./ df_residual
        s2[df_residual .== 0] .= 0
    else
        if dispersion === nothing
            dispersion = coxreid_disp_top(y, offsets, w, X, AveLogCPM2)
        end
        disp = compress_dispersions(y, dispersion)
        fit0 = glmFit(y; design, dispersion, offset=offsets, weights, prior_count=0)
        ave_ql_disp = compute_ave_qd(y, fit0.fitted_values, X, disp, AveLogCPM2, w)
        # Refit with the NB dispersion scaled by the average QL dispersion
        fit = glmFit(y; design, dispersion=dispersion ./ ave_ql_disp, offset=offsets, weights, rownames, colnames)
        fit.dispersion = dispersion isa AbstractVector && length(dispersion) == 1 ? Float64(only(dispersion)) :
                         dispersion isa Real ? Float64(dispersion) : Float64.(dispersion)
        out = compute_adjust_vec(y, fit.fitted_values, X, disp, ave_ql_disp, w)
        s2 = out.s2
        df_residual = out.df
        fit.df_residual_adj = df_residual
        fit.deviance_adj = out.deviance
        fit.average_ql_dispersion = ave_ql_disp
    end

    # Empirical Bayes moderation of the QL dispersions
    s2_fit = squeezeVar(s2, df_residual; covariate, robust, winsor_tail_p, legacy)
    fit.AveLogCPM = AveLogCPM2
    fit.df_prior = s2_fit.df_prior isa Real ? Float64(s2_fit.df_prior) : Float64.(s2_fit.df_prior)
    fit.s2_post = Float64.(s2_fit.var_post)
    fit.s2_prior = s2_fit.var_prior isa Real ? Float64(s2_fit.var_prior) : Float64.(s2_fit.var_prior)
    return fit
end

# ---------------------------------------------------------------------------
# glmQLFTest

# UPSHOT Gauss quadrature rule (ftest.c)
const _GQ_NODES = (0.1784842, 0.3512318, 0.5126905, 0.6576712, 0.7815140, 0.8802392, 0.9506755, 0.9905755)
const _GQ_WEIGHTS = (0.1765627, 0.1680041, 0.1540458, 0.1351364, 0.1118839, 0.0850362, 0.0554595, 0.0241483)
const _GQ_CENTRE = 0.08972310

"""
    glm_ftest(y, offsets, disp, weights, design, coef, deviance, s2post, df_total, lfc, logFCt, upshot)

edgeR's `glm_ftest_mat`: QL F-statistics and p-values for dropping the
`coef` columns of `design`; with a positive `lfc`, TREAT p-values for
|logFC| above the threshold, averaged over the threshold interval by
Gauss quadrature (`upshot = true`) or with the point null (`false`). The
F-statistic is then recomputed from the p-value.
"""
function glm_ftest(y::AbstractMatrix, offsets::AbstractMatrix, disp::AbstractMatrix, weights::AbstractMatrix,
                   design::Matrix{Float64}, coef::Vector{Int}, deviance::Vector{Float64}, s2post::Vector{Float64},
                   df_total::Vector{Float64}, lfc::Vector{Float64}, logFCt::Matrix{Float64}, upshot::Bool)
    ntag, nlib = size(y)
    ncoef = length(coef)
    design1 = design[:, coef]
    design0 = design[:, setdiff(1:size(design, 2), coef)]

    # Base null refit and the QL F-test
    dev0 = fit_glm(y, offsets, disp, weights, design0, 250, 1e-6, nothing).deviance
    pfbase = zeros(ntag)
    Fout = zeros(ntag)
    Pout = zeros(ntag)
    for g in 1:ntag
        LR0 = max(dev0[g] - deviance[g], 0.0)
        F0 = LR0 / ncoef / s2post[g]
        pfbase[g] = rpf(F0, ncoef, df_total[g]; lower_tail=false)
        Fout[g] = F0
        Pout[g] = pfbase[g]
    end
    any(>(0), lfc) || return (F=Fout, PValue=Pout)

    nnode = upshot ? 8 : 1
    nboundary = 1 << ncoef
    upshot && (Pout .= _GQ_CENTRE .* pfbase)
    nodep = zeros(ntag)
    for i in 1:nnode
        s = upshot ? _GQ_NODES[i] : 1.0
        fill!(nodep, 1.0)
        sel = [g for g in 1:ntag if any(abs(logFCt[g, c]) * LN2 > lfc[c] * s * LN2 for c in 1:ncoef)]
        nsub = length(sel)
        if nsub > 0
            ysub = Matrix{Float64}(y[sel, :])
            offbase = Matrix{Float64}(offsets[sel, :])
            dsub = expand(Matrix{Float64}(disp[sel, :]), nsub, nlib; byrow=true)
            wsub = expand(Matrix{Float64}(weights[sel, :]), nsub, nlib; byrow=true)
            mindev = fill(floatmax(Float64), nsub)
            offsub = Matrix{Float64}(undef, nsub, nlib)
            coefval = zeros(ncoef)
            for b in 0:nboundary-1
                sgn = [2.0 * ((b >> (c - 1)) & 1) - 1.0 for c in 1:ncoef]
                for (j, g) in enumerate(sel)
                    for c in 1:ncoef
                        coefval[c] = min(lfc[c] * s * LN2, abs(logFCt[g, c]) * LN2) * sgn[c]
                    end
                    for l in 1:nlib
                        e = offbase[j, l]
                        for c in 1:ncoef
                            e += design1[l, c] * coefval[c]
                        end
                        offsub[j, l] = e
                    end
                end
                devb = fit_glm(ysub, expand(offsub, nsub, nlib; byrow=true), dsub, wsub, design0, 250, 1e-6,
                               nothing).deviance
                for j in 1:nsub
                    mindev[j] = min(mindev[j], devb[j])
                end
            end
            for (j, g) in enumerate(sel)
                LR = max(mindev[j] - deviance[g], 0.0)
                Fs = LR / ncoef / s2post[g]
                nodep[g] = rpf(Fs, ncoef, df_total[g]; lower_tail=false)
            end
        end
        if upshot
            for g in 1:ntag
                Pout[g] += _GQ_WEIGHTS[i] * nodep[g]
            end
        else
            for g in 1:ntag
                Pout[g] = (pfbase[g] + nodep[g]) / 2.0
            end
        end
    end
    for g in 1:ntag
        Fout[g] = rqf(Pout[g], ncoef, df_total[g]; lower_tail=false)
    end
    return (F=Fout, PValue=Pout)
end

"""
    isBelowPoissonBound(glmfit) -> Vector{Bool}

Genes whose QL variance, `s2_post * (1 + dispersion * mu)`, falls below the
Poisson variance in some sample (edgeR's `.isBelowPoissonBound`).
"""
function isBelowPoissonBound(glmfit::DGEGLM)
    mu = glmfit.fitted_values
    ntag, nlib = size(mu)
    disp = expand(glmfit.dispersion, ntag, nlib; byrow=false)
    s2 = glmfit.s2_post
    return [any(s2[g] * (1 + disp[g, l] * mu[g, l]) < 1 for l in 1:nlib) for g in 1:ntag]
end

# The coefficient(s) to test, the comparison label and the log2 fold changes
# (shrunk and unshrunk), as glmQLFTest and glmTreat work them out
function _coef_and_logfc(glmfit::DGEGLM, design::Matrix{Float64}, coef, contrast)
    coef_names = glmfit.coef_names
    if contrast === nothing
        coef isa AbstractVector && length(coef) > 1 && (coef = unique(coef))
        if coef isa AbstractString || coef isa AbstractVector{<:AbstractString}
            wanted = coef isa AbstractString ? [String(coef)] : String.(coef)
            (coef_names !== nothing && all(in(coef_names), wanted)) ||
                throw(ArgumentError("One or more named coef arguments do not match a column of the design matrix."))
            idx = [findfirst(==(c), coef_names) for c in wanted]
            comparison = length(wanted) == 1 ? only(wanted) : wanted
        else
            idx = coef isa Integer ? [Int(coef)] : collect(Int, coef)
            comparison = coef_names === nothing ? nothing :
                         length(idx) == 1 ? coef_names[only(idx)] : coef_names[idx]
        end
        logFC = glmfit.coefficients[:, idx] ./ LN2
        unshrunk = glmfit.unshrunk_coefficients === nothing ? nothing : glmfit.unshrunk_coefficients[:, idx] ./ LN2
        lfc_names = coef_names === nothing ? string.(1:length(idx)) : coef_names[idx]
        return (coef=idx, design=design, comparison=comparison, logFC=logFC, unshrunk=unshrunk,
                lfc_names=lfc_names, contrast=nothing)
    end
    cnames = contrast isa DataFrame ? names(contrast) : nothing
    C = contrast isa AbstractVector ? reshape(Vector{Float64}(contrast), :, 1) : Matrix{Float64}(contrast)
    reform = contrastAsCoef(design, C; first=true)
    idx = reform.coef
    if length(idx) > 1
        comparison = "LR test on $(length(idx)) degrees of freedom"
    else
        c = vec(C)
        nz = findall(!=(0), c)
        comparison = join(["$(rnum(c[k]))*$(coef_names === nothing ? "" : coef_names[k])" for k in nz], " ")
    end
    logFC = (glmfit.coefficients * C) ./ LN2
    unshrunk = glmfit.unshrunk_coefficients === nothing ? nothing : (glmfit.unshrunk_coefficients * C) ./ LN2
    return (coef=idx, design=reform.design, comparison=comparison, logFC=logFC, unshrunk=unshrunk,
            lfc_names=cnames === nothing ? string.(1:size(C, 2)) : cnames, contrast=C)
end

# Rows of a fit, for the Poisson-bound refits
function _poisson_refit(glmfit::DGEGLM, i::Vector{Int})
    nlib = size(glmfit, 2)
    off = Matrix(glmfit.offset[i, :])
    w = glmfit.weights === nothing ? nothing : Matrix(glmfit.weights[i, :])
    start = glmfit.unshrunk_coefficients === nothing ? nothing : glmfit.unshrunk_coefficients[i, :]
    fit = glmFit(glmfit.counts[i, :]; design=glmfit.design, offset=off, weights=w, start, dispersion=0)
    fit.coef_names = glmfit.coef_names
    return fit
end

"""
    glmQLFTest(glmfit; coef=size(glmfit.design, 2), contrast=nothing, fc=1, lfc=nothing,
               poisson_bound=true, upshot=true)

Quasi-likelihood F-tests that one or more coefficients, or contrasts of
them, are zero (edgeR's `glmQLFTest`), for a fit from [`glmQLFit`](@ref).
`coef` and `contrast` work as in [`glmLRT`](@ref); a `DataFrame` contrast
names the fold-change columns of a multi-contrast test by its column
names, as a contrast matrix with column names does in R. With a fold-change
threshold (`fc > 1`, or `lfc > 0` on the log2 scale) genes are tested for
|logFC| above it, by UPSHOT (`upshot = true`, the default) or TREAT p-values.
For legacy fits, p-values are kept at least as large as a Poisson test's
when `poisson_bound` is true.

Returns a [`DGELRT`](@ref) whose table has `logFC`, `logCPM`, `F` and
`PValue`.
"""
function glmQLFTest(glmfit::DGEGLM; coef=size(glmfit.design, 2), contrast=nothing, fc::Real=1, lfc=nothing,
                    poisson_bound::Bool=true, upshot::Bool=true)
    glmfit.s2_post === nothing && throw(ArgumentError("need to run glmQLFit before glmQLFTest"))
    glmfit.counts === nothing && throw(ArgumentError("glmfit has no counts"))
    fit = copy(glmfit)
    nbeta = size(fit.design, 2)
    nbeta < 2 && throw(ArgumentError("Need at least two columns for design, usually the first is the intercept column"))
    t = _coef_and_logfc(fit, fit.design, coef, contrast)
    ncoef = length(t.coef)

    # NB dispersion, scaled by the average QL dispersion for the new method
    dispersion = fit.average_ql_dispersion === nothing ? fit.dispersion : fit.dispersion ./ fit.average_ql_dispersion

    # Fold-change threshold
    lfcv = lfc === nothing ? [log2(Float64(fc))] : Float64.(collect(lfc))
    length(lfcv) == 1 && (lfcv = fill(lfcv[1], ncoef))
    any(<(0), lfcv) && throw(ArgumentError("lfc should be non-negative"))
    length(lfcv) == ncoef || throw(ArgumentError("fc or lfc vector of wrong length"))

    if fit.df_residual_zeros === nothing
        df_residual = fit.df_residual_adj
        poisson_bound = false
    else
        df_residual = fit.df_residual_zeros
    end
    df_total = min.(fit.df_prior .+ df_residual, rsum(fit.df_residual))

    y = fit.counts
    disp = compress_dispersions(y, dispersion)
    w = compress_weights(y, fit.weights)
    logFCt = t.unshrunk === nothing ? t.logFC : t.unshrunk
    out = glm_ftest(y, fit.offset, disp, w, t.design, t.coef, fit.deviance, fit.s2_post, df_total, lfcv,
                    Matrix{Float64}(logFCt), upshot)
    F, pvalue = out.F, out.PValue

    # Not more significant than a chi-square test with Poisson variance
    if poisson_bound
        i = findall(isBelowPoissonBound(fit))
        if !isempty(i)
            pois = _poisson_refit(fit, i)
            pois_res = glmLRT(pois; coef=t.contrast === nothing ? t.coef : coef, contrast=t.contrast)
            pvalue[i] = max.(pvalue[i], pois_res.table.PValue)
        end
    end

    table = DataFrame(rownames=make_unique(fit.rownames))
    if ncoef == 1
        table.logFC = vec(t.logFC)
    else
        for k in axes(t.logFC, 2)
            table[!, column_label("logFC.$(t.lfc_names[k])")] = t.logFC[:, k]
        end
    end
    table.logCPM = fit.AveLogCPM
    table.F = F
    table.PValue = pvalue
    fit.counts = nothing
    return DGELRT(fit, table, t.comparison, Float64(ncoef), df_total, any(>(0), lfcv) ? lfcv : nothing)
end
