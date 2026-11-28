# SPDX-License-Identifier: GPL-2.0-or-later
#
# Rotation gene set tests: limma 4.0.0's roast and mroast (R/geneset-roast.R,
# .roastEffects; .zscoreTBailey in R/zscore.R) with edgeR's methods for
# DGEList and DGEGLM objects (R/geneset-DGEList.R, R/geneset-DGEGLM.R).
# Original authors: Gordon Smyth, Di Wu and Yunshun Chen.
#
# The rotations are random. R draws them with rnorm(); here they come from
# Julia's random numbers, or from `normals`, standard normal deviates to use
# instead (a vector, consumed in order, or a function of n): the tests
# replay R's draws that way.

# limma's .zscoreTBailey (Wallace 1959)
_zscoreT_bailey(x::Real, df::Real) = ((df + 0.125) / (df + 1.125)) * sqrt((df + 19 / 12) * log1p(x / (df + 1 / 12) * x)) * sign(x)

# A source of n standard normal deviates
function _normal_source(normals, rng)
    normals === nothing && return n -> randn(rng, n)
    normals isa Function && return normals
    v = Float64.(collect(normals))
    k = Ref(0)
    return function (n)
        k[] + n <= length(v) || throw(ArgumentError("normals has too few values for the rotations"))
        out = v[k[]+1:k[]+n]
        k[] += n
        return out
    end
end

# Mean of the k smallest values of x
_mean_lowest(x, k) = rmean(partialsort(x, 1:k))
_mean_highest(x, k) = (n = length(x); rmean(partialsort(x, n-k+1:n)))

# limma's .roastEffects: rows of `effects` are the genes of the set, the
# first column the primary effect, the others residual effects
function _roast_effects(effects::Matrix{Float64}; gene_weights=nothing, set_statistic="mean", var_prior, df_prior,
                        var_post, nrot::Integer=1999, approx_zscore::Bool=true, chunk::Integer=1000,
                        legacy::Bool=false, draw)
    legacy && (chunk = nrot)
    nset, neffects = size(effects)
    df_residual = neffects - 1
    df_total = df_prior .+ df_residual
    zscore(t, df) = approx_zscore && !legacy ? _zscoreT_bailey(t, min(df, 10000)) :
                    approx_zscore ? _zscoreT_hill(t, df) : zscoreT(t, df)

    # Observed z-statistics
    modt = effects[:, 1] ./ sqrt.(var_post)
    modt = zscore.(modt, df_total)

    # Active proportions
    if gene_weights === nothing
        a1 = rmean(modt .> sqrt(2))
        a2 = rmean(modt .< -sqrt(2))
    else
        gw = Float64.(collect(gene_weights))
        s = sign.(gw)
        ss = rsum(abs.(s))
        a1 = rsum(s .* modt .> sqrt(2)) / ss
        a2 = rsum(s .* modt .< -sqrt(2)) / ss
    end

    # Observed set statistics: down, up, upordown, mixed
    set_statistic = String(set_statistic)
    set_statistic in ("mean", "floormean", "mean50", "msq") ||
        throw(ArgumentError("set_statistic must be \"mean\", \"floormean\", \"mean50\" or \"msq\""))
    statobs = zeros(4)
    chimed = rqnorm(0.25; lower_tail=false)
    if nset % 2 == 0
        half1 = nset ÷ 2
        half2 = half1 + 1
    else
        half1 = half2 = nset ÷ 2 + 1
    end
    if set_statistic == "mean"
        gene_weights === nothing || (modt = gw .* modt)
        m = rmean(modt)
        statobs[1], statobs[2], statobs[4] = -m, m, rmean(abs.(modt))
    elseif set_statistic == "floormean"
        amodt = max.(abs.(modt), chimed)
        if gene_weights !== nothing
            amodt = gw .* amodt
            modt = gw .* modt
        end
        statobs[1] = rmean(max.(-modt, 0.0))
        statobs[2] = rmean(max.(modt, 0.0))
        statobs[3] = max(statobs[1], statobs[2])
        statobs[4] = rmean(amodt)
    elseif set_statistic == "mean50"
        gene_weights === nothing || (modt = gw .* modt)
        statobs[1] = -_mean_lowest(modt, half1)
        statobs[2] = _mean_highest(modt, nset - half2 + 1)
        statobs[3] = max(statobs[1], statobs[2])
        statobs[4] = _mean_highest(abs.(modt), nset - half2 + 1)
    else
        modt2 = modt .^ 2
        if gene_weights !== nothing
            modt2 = abs.(gw) .* modt2
            modt = gw .* modt
        end
        statobs[1] = rsum(modt2[modt .< 0]) / nset
        statobs[2] = rsum(modt2[modt .> 0]) / nset
        statobs[3] = max(statobs[1], statobs[2])
        statobs[4] = rmean(modt2)
    end

    # Rotations, in chunks of at most `chunk`
    nchunk = cld(nrot, chunk)
    nroti = cld(nrot, nchunk)
    overshoot = nchunk * nroti - nrot
    count = zeros(Int, 4)
    findf = isfinite.(df_prior)
    eff2 = [rsum(view(effects, g, :) .^ 2) for g in 1:nset]
    gwr = gene_weights === nothing ? nothing : gw
    for chunki in 1:nchunk
        chunki == nchunk && (nroti -= overshoot)
        R = reshape(draw(nroti * neffects), nroti, neffects)
        R ./= sqrt.([rsum(view(R, r, :) .^ 2) for r in 1:nroti])
        modtr = effects * R'                                   # genes x rotations
        if all(findf)
            s2r = (eff2 .- modtr .^ 2) ./ df_residual
            s2r = (df_prior .* var_prior .+ df_residual .* s2r) ./ df_total
        elseif any(findf)
            s2r = (eff2 .- modtr .^ 2) ./ df_residual
            s20 = var_prior isa AbstractVector && length(var_prior) > 1 ? var_prior[findf] : var_prior
            # as in limma, genes with infinite df_prior keep the residual variances
            s2r[findf, :] = (df_prior[findf] .* s20 .+ df_residual .* s2r[findf, :]) ./ df_total[findf]
        else
            s2r = var_prior
        end
        modtr = zscore.(modtr ./ sqrt.(s2r), df_total)

        statrot = zeros(nroti, 4)
        if set_statistic == "mean"
            gwr === nothing || (modtr = gwr .* modtr)
            for r in 1:nroti
                m = rmean(view(modtr, :, r))
                statrot[r, 1], statrot[r, 2], statrot[r, 4] = -m, m, rmean(abs.(view(modtr, :, r)))
            end
            count[1] += count_gt(statrot[:, 1:2], statobs[1])
            count[2] += count_gt(statrot[:, 1:2], statobs[2])
            count[4] += count_gt(statrot[:, 4], statobs[4])
        else
            if set_statistic == "floormean"
                amodtr = max.(abs.(modtr), chimed)
                if gwr !== nothing
                    amodtr = gwr .* amodtr
                    modtr = gwr .* modtr
                end
                for r in 1:nroti
                    statrot[r, 1] = rmean(max.(-view(modtr, :, r), 0.0))
                    statrot[r, 2] = rmean(max.(view(modtr, :, r), 0.0))
                    statrot[r, 4] = rmean(view(amodtr, :, r))
                end
            elseif set_statistic == "mean50"
                gwr === nothing || (modtr = gwr .* modtr)
                for r in 1:nroti
                    col = modtr[:, r]
                    statrot[r, 1] = -_mean_lowest(col, half1)
                    statrot[r, 2] = _mean_highest(col, nset - half2 + 1)
                    statrot[r, 4] = _mean_highest(abs.(col), nset - half2 + 1)
                end
            else
                # limma replaces gene.weights by sqrt(abs(gene.weights)) in every
                # chunk, so later chunks use repeated square roots: followed
                if gwr !== nothing
                    gwr = sqrt.(abs.(gwr))
                    modtr = gwr .* modtr
                end
                for r in 1:nroti
                    statrot[r, 1] = rmean(max.(-view(modtr, :, r), 0.0) .^ 2)
                    statrot[r, 2] = rmean(max.(view(modtr, :, r), 0.0) .^ 2)
                    statrot[r, 4] = rmean(view(modtr, :, r) .^ 2)
                end
            end
            statrot[:, 3] .= max.(statrot[:, 1], statrot[:, 2])
            count[1] += count_gt(statrot[:, 1:2], statobs[1])
            count[2] += count_gt(statrot[:, 1:2], statobs[2])
            count[3] += count_gt(statrot[:, 3], statobs[3])
            count[4] += count_gt(statrot[:, 4], statobs[4])
        end
    end

    set_statistic == "mean" && (count[3] = min(count[1], count[2]))
    p = (count .+ 1) ./ ([2, 2, 1, 1] .* nrot .+ 1)
    return (p_value=DataFrame(rownames=["Down", "Up", "UpOrDown", "Mixed"],
                              Active_Prop=[a2, a1, max(a1, a2), a1 + a2], P_Value=p),
            ngenes_in_set=nset)
end
count_gt(x, v) = count(>(v), x)

# Effects, posterior variances and priors for roast and mroast (matrix data)
function _roast_setup(y, design, contrast, var_prior, df_prior, trend, robust, winsor_tail_p)
    Y = Matrix{Float64}(y)
    X, cn = _design(design)
    contrast === nothing && (contrast = size(X, 2))
    contrast isa AbstractString && (contrast = findfirst(==(contrast), cn))
    E = _lm_effects(Y, X, contrast)
    df_residual = size(E, 2) - 1
    s2 = [rmean(view(E, g, 2:size(E, 2)) .^ 2) for g in axes(E, 1)]
    if var_prior === nothing || df_prior === nothing
        covariate = trend ? [rmean(view(Y, g, :)) for g in axes(Y, 1)] : nothing
        sv = squeezeVar(s2, df_residual; covariate, robust, winsor_tail_p)
        var_prior, df_prior, var_post = sv.var_prior, sv.df_prior, sv.var_post
    else
        var_post = _squeezeVar(s2, df_residual, var_prior, df_prior)
    end
    return E, var_prior, df_prior, var_post
end
_sub(x, g) = x isa AbstractVector && length(x) > 1 ? x[g] : x

"""
    roast(y::AbstractMatrix; index=nothing, design, contrast=nothing, ID, set_statistic="mean",
          gene_weights=nothing, var_prior=nothing, df_prior=nothing, nrot=1999, approx_zscore=true,
          legacy=false, trend=false, robust=false, winsor_tail_p=(0.05, 0.1), normals=nothing,
          rng=Random.default_rng())
    roast(y::DGEList; index=nothing, design=nothing, contrast=nothing, geneid=nothing, set_statistic="mean",
          gene_weights=nothing, nrot=1999, normals=nothing, rng)
    roast(fit::DGEGLM; <the same>)

Rotation gene set test (limma's `roast`, with edgeR's methods for count
data): is the gene set `index` (indices, `Bool`s or IDs) differentially
expressed for the `contrast` (a coefficient number or name, or a vector of
weights) of a linear model? The p-values come from `nrot` random rotations
of the residual space. `set_statistic` is `"mean"`, `"floormean"`,
`"mean50"` or `"msq"`; `gene_weights` weight (and sign) the genes of the
set. For a `DGEList` or a fit, the counts are first turned into normal
z-scores ([`zscoreDGE`](@ref)). Several sets give [`mroast`](@ref).

Returns `(p_value, ngenes_in_set)`: a DataFrame with rows `Down`, `Up`,
`UpOrDown` and `Mixed`, the proportion of genes active in each direction
(`Active_Prop`) and the p-values (`P_Value`).

The rotations use Julia's random numbers (`rng`), so p-values vary from
run to run as in R; `normals` supplies the standard normal deviates instead
(a vector consumed in order, or a function of n), for example to replay
R's `rnorm()` draws.
"""
function roast(y::AbstractMatrix{<:Real}; index=nothing, design, contrast=nothing, ID=string.(1:size(y, 1)),
               set_statistic="mean", gene_weights=nothing, var_prior=nothing, df_prior=nothing, nrot::Integer=1999,
               approx_zscore::Bool=true, legacy::Bool=false, trend::Bool=false, robust::Bool=false,
               winsor_tail_p=(0.05, 0.1), normals=nothing, rng=Random.default_rng())
    _is_set_list(index) &&
        return mroast(y; index, design, contrast, ID, set_statistic, gene_weights, var_prior, df_prior, nrot,
                      approx_zscore, legacy, trend, robust, winsor_tail_p, normals, rng)
    E, vp, dp, vpost = _roast_setup(y, design, contrast, var_prior, df_prior, trend, robust, winsor_tail_p)
    ngenes = size(E, 1)
    g = index === nothing ? collect(1:ngenes) : only(_gene_sets(index, ID)[2])
    lgw = gene_weights === nothing ? 0 : length(gene_weights)
    lgw in (0, length(g), ngenes) ||
        throw(DimensionMismatch("length of gene_weights doesn't agree with number of genes or size of set"))
    gw = lgw > length(g) ? collect(gene_weights)[g] : gene_weights
    return _roast_effects(E[g, :]; gene_weights=gw, set_statistic, var_prior=_sub(vp, g), df_prior=_sub(dp, g),
                          var_post=vpost[g], nrot, approx_zscore, legacy, draw=_normal_source(normals, rng))
end

_is_set_list(index) = index isa NamedTuple || index isa AbstractDict || index isa AbstractVector{<:Pair} ||
                      (index isa AbstractVector && !isempty(index) && first(index) isa AbstractVector)

"""
    mroast(y::AbstractMatrix; index=nothing, design, contrast=nothing, ID, set_statistic="mean",
           gene_weights=nothing, var_prior=nothing, df_prior=nothing, nrot=1999, approx_zscore=true,
           legacy=false, trend=false, robust=false, winsor_tail_p=(0.05, 0.1), midp=true,
           sort="directional", normals=nothing, rng=Random.default_rng())
    mroast(y::DGEList; index=nothing, design=nothing, contrast=nothing, geneid=nothing, ...)
    mroast(fit::DGEGLM; ...)

[`roast`](@ref) for several gene sets (limma's `mroast`), given as for
[`camera`](@ref). `gene_weights` has one value per gene of `y`. Returns a
DataFrame with `rownames` (the set names), `NGenes`, `PropDown`, `PropUp`,
`Direction`, `PValue`, `FDR`, `PValue_Mixed` and `FDR_Mixed`, sorted by
`sort` (`"directional"`, `"mixed"` or `"none"`). With `midp`, the FDRs
are computed from mid-p-values. As in limma the FDRs are always
Benjamini-Hochberg.
"""
function mroast(y::AbstractMatrix{<:Real}; index=nothing, design, contrast=nothing, ID=string.(1:size(y, 1)),
                set_statistic="mean", gene_weights=nothing, var_prior=nothing, df_prior=nothing, nrot::Integer=1999,
                approx_zscore::Bool=true, legacy::Bool=false, trend::Bool=false, robust::Bool=false,
                winsor_tail_p=(0.05, 0.1), adjust_method="BH", midp::Bool=true, sort="directional",
                normals=nothing, rng=Random.default_rng())
    E, vp, dp, vpost = _roast_setup(y, design, contrast, var_prior, df_prior, trend, robust, winsor_tail_p)
    ngenes = size(E, 1)
    gene_weights === nothing || length(gene_weights) == ngenes ||
        throw(DimensionMismatch("gene_weights vector should be of length nrow(y)"))
    setnames, sets = index === nothing ? (["set1"], [collect(1:ngenes)]) : _gene_sets(index, ID)
    nsets = length(sets)
    nsets == 0 && throw(ArgumentError("index is empty"))
    allunique(setnames) || throw(ArgumentError("Gene sets don't have unique names"))
    draw = _normal_source(normals, rng)
    pv = zeros(nsets, 4)
    active = zeros(nsets, 4)
    NGenes = zeros(Int, nsets)
    for (i, g) in enumerate(sets)
        gw = gene_weights === nothing ? nothing : collect(gene_weights)[g]
        out = _roast_effects(E[g, :]; gene_weights=gw, set_statistic, var_prior=_sub(vp, g), df_prior=_sub(dp, g),
                             var_post=vpost[g], nrot, approx_zscore, legacy, draw)
        pv[i, :] = out.p_value.P_Value
        active[i, :] = out.p_value.Active_Prop
        NGenes[i] = out.ngenes_in_set
    end
    Direction = [pv[i, 2] < pv[i, 1] ? "Up" : "Down" for i in 1:nsets]
    TwoSidedP2 = pv[:, 3]
    MixedP2 = pv[:, 4]
    if midp
        TwoSidedP2 = TwoSidedP2 .- 1 / 2 / (nrot + 1)
        MixedP2 = MixedP2 .- 1 / 2 / (nrot + 1)
    end
    tab = DataFrame(rownames=setnames, NGenes=NGenes, PropDown=active[:, 1], PropUp=active[:, 2],
                    Direction=Direction, PValue=pv[:, 3], FDR=p_adjust(TwoSidedP2; method="BH"),
                    PValue_Mixed=pv[:, 4], FDR_Mixed=p_adjust(MixedP2; method="BH"))
    if midp
        tab.FDR = max.(tab.FDR, pv[:, 3])
        tab.FDR_Mixed = max.(tab.FDR_Mixed, pv[:, 4])
    end
    sort isa Bool && (sort = sort ? "directional" : "none")
    sort = String(sort)
    sort in ("directional", "mixed", "none") || throw(ArgumentError("sort must be \"directional\", \"mixed\" or \"none\""))
    sort == "none" && return tab
    if sort == "directional"
        prop = max.(tab.PropUp, tab.PropDown)
        o = Base.sort(collect(1:nsets); alg=MergeSort, by=i -> (tab.PValue[i], -prop[i], -tab.NGenes[i], tab.PValue_Mixed[i]))
    else
        prop = tab.PropUp .+ tab.PropDown
        o = Base.sort(collect(1:nsets); alg=MergeSort, by=i -> (tab.PValue_Mixed[i], -prop[i], -tab.NGenes[i], tab.PValue[i]))
    end
    return tab[o, :]
end

# edgeR's methods: z-scores of the counts, then roast with var_prior = 1 and
# df_prior = Inf
_coef_index(contrast, D, cn) = contrast === nothing ? size(D, 2) :
                               contrast isa AbstractString ? findfirst(==(contrast), cn) : contrast
_set_ids(geneid, rownames, genes) = geneid === nothing ? rownames :
                                    geneid isa AbstractString ? string.(genes[!, geneid]) : string.(collect(geneid))

function _dgelist_design(y::DGEList, design)
    design === nothing || return _design(design)
    return group_design(droplevels!(categorical(collect(y.samples.group))))
end

for f in (:roast, :mroast)
    @eval begin
        function $f(y::DGEList; index=nothing, design=nothing, contrast=nothing, geneid=nothing, kwargs...)
            D, cn = _dgelist_design(y, design)
            c = _coef_index(contrast, D, cn)
            z = zscoreDGE(y; design=D, contrast=c)
            return $f(z; index, design=D, contrast=c, ID=_set_ids(geneid, y.rownames, y.genes), var_prior=1.0,
                      df_prior=Inf, approx_zscore=true, kwargs...)
        end
        function $f(fit::DGEGLM; index=nothing, design=nothing, contrast=nothing, geneid=nothing, kwargs...)
            D, cn = design === nothing ? (fit.design, fit.coef_names) : _design(design)
            c = _coef_index(contrast, D, cn)
            z = zscoreDGE(fit; design=D, contrast=c)
            return $f(z; index, design=D, contrast=c, ID=_set_ids(geneid, fit.rownames, fit.genes), var_prior=1.0,
                      df_prior=Inf, approx_zscore=true, kwargs...)
        end
    end
end
