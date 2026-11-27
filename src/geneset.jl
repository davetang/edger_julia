# Gene set tests: edgeR 5.0.0's R/zscoreNBinom.R and the camera and fry
# methods of R/geneset-DGEList.R and R/geneset-DGEGLM.R (.zscoreDGE,
# .zscoreGLM), with limma 4.0.0's camera.default, fry.default, .fryEffects,
# .lmEffects, rankSumTestWithCorrelation, logcosh, logsumexp and the Hill
# approximation of zscoreT.
# Original authors: Gordon Smyth, Di Wu, Goknur Giner, Yunshun Chen, Aaron Lun.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# limma's logcosh and logsumexp
_logcosh(x::Float64) = abs(x) < 1e-4 ? 0.5 * x^2 : abs(x) < 17 ? log(cosh(x)) : abs(x) - log(2.0)

function _logsumexp(x::Float64, y::Float64)
    mi, ma = min(x, y), max(x, y)
    (isnan(x) || isnan(y)) && return NaN
    ma == Inf && return Inf
    mi == -Inf && return ma
    m = (x + y) / 2
    return m + _logcosh(ma - m) + log(2.0)
end

"""
    rpnbinom_mu(x, size, mu; lower_tail=true, log_p=false)

R's `pnbinom` with the `mu` parametrization (TOMS 708 `bratio` with
`size/(size+mu)` and `mu/(size+mu)`).
"""
function rpnbinom_mu(x::Real, size::Real, mu::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(size) || isnan(mu)) && return NaN
    (mu < 0 || size < 0) && return NaN
    x < 0 && return _dt0(lower_tail, log_p)
    isinf(x) && return _dt1(lower_tail, log_p)
    x = floor(x + 1e-7)
    return _pbeta_core(size / (size + mu), mu / (size + mu), Float64(size), x + 1; lower_tail, log_p)
end

"""
    zscoreNBinom(q, size, mu)

edgeR's `zscoreNBinom` (mid-p method): z-scores with the same tail
probabilities as `q` under negative binomial distributions with the given
`size` and mean `mu` (non-integer `q` allowed). Arguments are recycled to
the shape of `q`.
"""
function zscoreNBinom(q::AbstractArray{<:Real}, size, mu)
    n = length(q)
    sz = size isa Real ? fill(Float64(size), n) : vec(Float64.(collect(size)))
    m = mu isa Real ? fill(Float64(mu), n) : vec(Float64.(collect(mu)))
    sz = [sz[mod1(k, length(sz))] for k in 1:n]
    m = [m[mod1(k, length(m))] for k in 1:n]
    z = Float64.(q)
    for k in 1:n
        qk = Float64(q[k])
        qr = round(qk)
        logd = rdnbinom_mu(qr, sz[k], m[k]; log_p=true)
        delta = qk - qr
        if qr == 0
            z[k] = rqnorm(logd + log(delta + 0.5); lower_tail=true, log_p=true)
        elseif qk >= m[k]
            logp = rpnbinom_mu(qr + 0.5, sz[k], m[k]; lower_tail=false, log_p=true)
            logp = _logsumexp(logp, logd + log(0.5 - delta))
            z[k] = rqnorm(logp; lower_tail=false, log_p=true)
        else
            logp = rpnbinom_mu(qr - 0.5, sz[k], m[k]; lower_tail=true, log_p=true)
            logp = _logsumexp(logp, logd + log(delta + 0.5))
            z[k] = rqnorm(logp; lower_tail=true, log_p=true)
        end
    end
    return z
end

# The design and null design for a coefficient or contrast (.zscoreDGE)
function _zscore_designs(design::Matrix{Float64}, coef_names, contrast)
    nbeta = size(design, 2)
    nbeta < 2 && throw(ArgumentError("design matrix must have at least two columns"))
    if contrast isa AbstractString
        (coef_names !== nothing && contrast in coef_names) ||
            throw(ArgumentError("contrast doesn't match any column of design"))
        contrast = findfirst(==(contrast), coef_names)
    end
    if contrast isa Integer
        return design, design[:, setdiff(1:nbeta, contrast)]
    end
    X = contrastAsCoef(design, contrast; first=false).design
    return X, X[:, 1:nbeta-1]
end

"""
    zscoreDGE(y::DGEList; design=nothing, contrast=size(design, 2))
    zscoreDGE(fit::DGEGLM; design=fit.design, contrast=size(design, 2))

edgeR's `.zscoreDGE` and `.zscoreGLM`: negative binomial z-scores of the
counts under the null model without the tested coefficient or contrast,
as used by the gene set tests. For a QL fit, counts are first divided by
the prior QL dispersion (at least 1).
"""
function zscoreDGE(y::DGEList; design=nothing, contrast=nothing)
    any(i -> all(<=(1e-8), view(y.counts, i, :)), axes(y.counts, 1)) &&
        @warn "$(count(i -> all(<=(1e-8), view(y.counts, i, :)), axes(y.counts, 1))) rows with all zero counts"
    dispersion = getDispersion(y)
    dispersion === nothing &&
        throw(ArgumentError("Dispersion estimate not found. Please estimate the dispersion(s) before you proceed."))
    if design === nothing
        g = droplevels!(categorical(collect(y.samples.group)))
        length(levels(g)) < 2 && throw(ArgumentError("design not supplied and samples all belong to the same group"))
        X, names = group_design(g)
        design = DataFrame(X, names)
    end
    D, coef_names = _design(design)
    contrast === nothing && (contrast = size(D, 2))
    _, D0 = _zscore_designs(D, coef_names, contrast)
    fit0 = glmFit(y; design=D0, prior_count=0)
    return zscoreNBinom(y.counts, 1 ./ dispersion, max.(fit0.fitted_values, 1e-17))
end

function zscoreDGE(fit::DGEGLM; design=nothing, contrast=nothing)
    fit.counts === nothing && throw(ArgumentError("fit has no counts"))
    counts = fit.counts
    if fit.average_ql_dispersion !== nothing
        counts = counts ./ max.(1, fit.s2_prior)
    end
    D, coef_names = design === nothing ? (fit.design, fit.coef_names) : _design(design)
    contrast === nothing && (contrast = size(D, 2))
    _, D0 = _zscore_designs(D, coef_names, contrast)
    fit0 = glmFit(counts; design=D0, dispersion=fit.dispersion, offset=fit.offset, weights=fit.weights, prior_count=0)
    return zscoreNBinom(counts, 1 ./ fit.dispersion, max.(fit0.fitted_values, 1e-17))
end

# ---------------------------------------------------------------------------
# Gene sets

# Set names and gene indices: a single set (indices, Bools or gene IDs), or
# a collection of sets as name => set pairs, a NamedTuple or a Dict (sorted
# by name)
function _gene_sets(index, ID::AbstractVector)
    single(s) = s isa AbstractVector && (isempty(s) || !(first(s) isa AbstractVector) && !(first(s) isa Pair))
    resolve(s) = eltype(s) <: Bool ? findall(s) :
                 eltype(s) <: Integer ? collect(Int, s) : findall(in(Set(string.(s))), ID)
    if index === nothing
        return ["set1"], [collect(1:length(ID))]
    elseif single(index)
        return ["set1"], [resolve(index)]
    elseif index isa NamedTuple
        return String.(collect(string.(keys(index)))), [resolve(v) for v in values(index)]
    elseif index isa AbstractDict
        ks = sort(collect(keys(index)); by=string)
        return string.(ks), [resolve(index[k]) for k in ks]
    elseif index isa AbstractVector{<:Pair}
        return [string(p.first) for p in index], [resolve(p.second) for p in index]
    else
        n = length(index)
        w = 1 + floor(Int, log10(n))
        return ["set" * lpad(k, w, '0') for k in 1:n], [resolve(s) for s in index]
    end
end

# R's var (sample variance)
_rvar(x) = (m = rmean(x); rsum((x .- m) .^ 2) / (length(x) - 1))

"""
    rankSumTestWithCorrelation(index, statistics; correlation=0, df=Inf)

limma's `rankSumTestWithCorrelation`: a Wilcoxon-Mann-Whitney rank sum test
of the genes in `index` against the rest, allowing for correlation between
them. Returns `(less, greater)` p-values.
"""
function rankSumTestWithCorrelation(index, statistics::AbstractVector{<:Real}; correlation::Real=0, df::Real=Inf)
    n = length(statistics)
    r = rank_average(Float64.(statistics))
    r1 = r[index]
    n1 = length(r1)
    n2 = n - n1
    U = n1 * n2 + n1 * (n1 + 1) / 2 - rsum(r1)
    mu = n1 * n2 / 2
    if correlation == 0 || n1 == 1
        sigma2 = n1 * n2 * (n + 1) / 12
    else
        sigma2 = asin(1) * n1 * n2 + asin(0.5) * n1 * n2 * (n2 - 1) + asin(correlation / 2) * n1 * (n1 - 1) * n2 * (n2 - 1) +
                 asin((correlation + 1) / 2) * n1 * (n1 - 1) * n2
        sigma2 = sigma2 / 2 / π
    end
    ur = unique(r)
    if length(ur) != length(r)
        nties = [count(==(v), r) for v in sort(ur)]
        adjustment = rsum(nties .* (nties .+ 1) .* (nties .- 1)) / (n * (n + 1) * (n - 1))
        sigma2 = sigma2 * (1 - adjustment)
    end
    zlower = (U + 0.5 - mu) / sqrt(sigma2)
    zupper = (U - 0.5 - mu) / sqrt(sigma2)
    return (less=rpt(zupper, df; lower_tail=false), greater=rpt(zlower, df))
end

# limma's .zscoreTHill
function _zscoreT_hill(x::Real, df::Real)
    df = min(df, 1e100)
    A = df - 0.5
    B = 48 * A * A
    z = A * log1p(x / df * x)
    z = (((((-0.4 * z - 3.3) * z - 24) * z - 85.5) / (0.8 * z * z + 100 + B) + z + 3) / B + 1) * sqrt(z)
    return z * sign(x)
end

"""
    camera(y::DGEList, index; design=nothing, contrast=size(design, 2), weights=nothing,
           use_ranks=false, allow_neg_cor=false, inter_gene_cor=0.01, sort=true)
    camera(fit::DGEGLM, index; ...)
    camera(y::AbstractMatrix, index; design, contrast=size(design, 2), weights=nothing, use_ranks=false,
           allow_neg_cor=false, inter_gene_cor=0.01, trend_var=false, sort=true, directional=true)

Competitive gene set test allowing for correlation between genes (limma's
`camera`; for counts, edgeR's method on negative binomial z-scores, see
[`zscoreDGE`](@ref)). `index` is one set (gene indices, a `Bool` vector or
gene IDs) or several, as `name => set` pairs, a NamedTuple or a Dict.
`inter_gene_cor = NaN` estimates the correlation for each set. Returns a
DataFrame with `rownames` (set names), `NGenes`, `Correlation` (when
estimated), `Direction`, `PValue` and, for several sets, `FDR`, sorted by
p-value.
"""
function camera(y::DGEList, index; design=nothing, contrast=nothing, weights=nothing, use_ranks::Bool=false,
                allow_neg_cor::Bool=false, inter_gene_cor::Real=0.01, sort::Bool=true)
    if design === nothing
        g = droplevels!(categorical(collect(y.samples.group)))
        X, names = group_design(g)
        design = DataFrame(X, names)
    end
    D, cn = _design(design)
    contrast === nothing && (contrast = size(D, 2))
    z = zscoreDGE(y; design, contrast)
    return camera(z, index; design=D, contrast=contrast isa AbstractString ? findfirst(==(contrast), cn) : contrast,
                  weights, use_ranks, allow_neg_cor, inter_gene_cor, trend_var=false, sort, ID=y.rownames)
end

function camera(fit::DGEGLM, index; design=nothing, contrast=nothing, weights=nothing, use_ranks::Bool=false,
                allow_neg_cor::Bool=false, inter_gene_cor::Real=0.01, sort::Bool=true)
    D, cn = design === nothing ? (fit.design, fit.coef_names) : _design(design)
    contrast === nothing && (contrast = size(D, 2))
    z = zscoreDGE(fit; design=D, contrast)
    return camera(z, index; design=D, contrast=contrast isa AbstractString ? findfirst(==(contrast), cn) : contrast,
                  weights, use_ranks, allow_neg_cor, inter_gene_cor, trend_var=false, sort, ID=fit.rownames)
end

function camera(y::AbstractMatrix{<:Real}, index; design, contrast=nothing, weights=nothing, use_ranks::Bool=false,
                allow_neg_cor::Bool=false, inter_gene_cor::Real=0.01, trend_var::Bool=false, sort::Bool=true,
                directional::Bool=true, ID=string.(1:size(y, 1)))
    Y = Matrix{Float64}(y)
    G, n = size(Y)
    G < 3 && throw(ArgumentError("Too few genes in dataset: need at least 3"))
    setnames, sets = _gene_sets(index, ID)
    nsets = length(sets)
    X, _ = _design(design)
    p = size(X, 2)
    df_residual = n - p
    df_residual < 1 && throw(ArgumentError("No residual df: cannot compute t-tests"))
    fixed_cor = !isnan(inter_gene_cor)
    if !directional && !use_ranks
        use_ranks = true
        @warn "Setting `use_ranks=true` for non-directional tests"
    end
    df_camera = fixed_cor ? (use_ranks ? Inf : G - 2.0) : min(df_residual, G - 2.0)

    if weights !== nothing
        any(<=(0), weights) && throw(ArgumentError("weights must be positive"))
        if weights isa AbstractVector && length(weights) == n
            sw = sqrt.(Float64.(weights))
            Y = Y .* sw'
            X = X .* sw
            weights = nothing
        elseif weights isa AbstractVector && length(weights) == G
            weights = repeat(Float64.(weights), 1, n)
        end
    end
    contrast === nothing && (contrast = p)
    if contrast isa Integer
        j = [setdiff(1:p, contrast); contrast]
        contrast < p && (X = X[:, j])
    else
        Cq = rqr(reshape(Float64.(collect(contrast)), :, 1))
        X = Matrix(qr_qty(Cq, Matrix(X'))')
        Cq.qr[1, 1] < 0 && (X[:, 1] .= -X[:, 1])
        X = X[:, [2:p; 1]]
    end

    if weights === nothing
        Q = rqr(X)
        Q.rank < p && throw(ArgumentError("design matrix is not of full rank"))
        effects = qr_qty(Q, Matrix(Y'))
        unscaledt = effects[p, :]
        Q.qr[p, p] < 0 && (unscaledt = -unscaledt)
    else
        W = Matrix{Float64}(weights)
        size(W) == size(Y) || throw(DimensionMismatch("weights not conformal with y"))
        effects = zeros(n, G)
        unscaledt = zeros(G)
        sw = sqrt.(W)
        for g in 1:G
            Q = rqr(X .* sw[g, :])
            Q.rank < p && throw(ArgumentError("weighted design matrix not of full rank for gene $g"))
            effects[:, g] = qr_qty(Q, Y[g, :] .* sw[g, :])
            unscaledt[g] = effects[p, g]
            Q.qr[p, p] < 0 && (unscaledt[g] = -unscaledt[g])
        end
    end

    U = effects[p+1:end, :]
    sigma2 = [rmean(view(U, :, g) .^ 2) for g in 1:G]
    U = Matrix(U') ./ sqrt.(max.(sigma2, 1e-8))
    A = trend_var ? [rmean(view(Y, g, :)) for g in 1:G] : nothing
    sv = squeezeVar(sigma2, df_residual; covariate=A)
    modt = unscaledt ./ sqrt.(sv.var_post)
    if use_ranks
        Stat = directional ? modt : abs.(modt)
    else
        df_total = min.(df_residual .+ sv.df_prior, G * df_residual)
        Stat = _zscoreT_hill.(modt, df_total)
    end
    if !use_ranks
        meanStat = rmean(Stat)
        varStat = _rvar(Stat)
    end

    NGenes = zeros(Int, nsets)
    Correlation = zeros(nsets)
    Down = ones(nsets)
    Up = ones(nsets)
    for i in 1:nsets
        iset = sets[i]
        m = length(iset)
        m2 = G - m
        if fixed_cor
            correlation = Float64(inter_gene_cor)
            vif = 1 + (m - 1) * correlation
        elseif m > 1
            Uset = U[iset, :]
            vif = m * rmean([rmean(view(Uset, :, k)) for k in axes(Uset, 2)] .^ 2)
            correlation = (vif - 1) / (m - 1)
        else
            vif = 1.0
            correlation = NaN
        end
        NGenes[i] = m
        Correlation[i] = correlation
        if use_ranks
            allow_neg_cor || (correlation = max(0, correlation))
            out = rankSumTestWithCorrelation(iset, Stat; correlation, df=df_camera)
            Down[i], Up[i] = out.less, out.greater
        else
            allow_neg_cor || (vif = max(1, vif))
            delta = G / m2 * (rmean(Stat[iset]) - meanStat)
            varStatPooled = ((G - 1) * varStat - delta^2 * m * m2 / G) / (G - 2)
            two_sample_t = delta / sqrt(varStatPooled * (vif / m + 1 / m2))
            Down[i] = rpt(two_sample_t, df_camera)
            Up[i] = rpt(two_sample_t, df_camera; lower_tail=false)
        end
    end
    TwoSided = 2 .* min.(Down, Up)
    tab = DataFrame(rownames=setnames, NGenes=NGenes)
    fixed_cor || (tab.Correlation = Correlation)
    if directional
        tab.Direction = [Down[i] < Up[i] ? "Down" : "Up" for i in 1:nsets]
        tab.PValue = TwoSided
    else
        tab.PValue = Up
    end
    nsets > 1 && (tab.FDR = p_adjust(tab.PValue; method="BH"))
    if sort && nsets > 1
        tab = tab[r_order(tab.PValue), :]
    end
    return tab
end

# ---------------------------------------------------------------------------
# fry

# limma's .lmEffects (no weights or blocks): the contrast effect and the
# residual effects of each gene's linear model
function _lm_effects(Y::Matrix{Float64}, X::Matrix{Float64}, contrast)
    G, n = size(Y)
    p = size(X, 2)
    n <= p && throw(ArgumentError("No residual degrees of freedom"))
    if contrast isa Integer
        contrast < p && (X = hcat(X[:, setdiff(1:p, contrast)], X[:, contrast:contrast]))
    else
        length(contrast) == p || throw(DimensionMismatch("length of contrast must match column dimension of design"))
        X = contrastAsCoef(X, contrast; first=false).design
    end
    Q = rqr(X)
    Q.rank < p && throw(ArgumentError("design must be full column rank"))
    E = Matrix(qr_qty(Q, Matrix(Y'))')
    signc = sign(Q.qr[p, p])
    p > 1 && (E = E[:, p:n])
    signc < 0 && (E[:, 1] .= signc .* E[:, 1])
    return E
end

# limma's .fryEffects
function _fry_effects(effects::Matrix{Float64}, setnames, sets; gene_weights=nothing, sort="directional")
    neffects = size(effects, 2)
    df_residual = neffects - 1
    nsets = length(sets)
    NGenes = zeros(Int, nsets)
    t_stat = zeros(nsets)
    PMixed = zeros(nsets)
    for i in 1:nsets
        iset = sets[i]
        ES = effects[iset, :]
        gene_weights === nothing || (ES = gene_weights[iset] .* ES)
        M = [rmean(view(ES, :, k)) for k in 1:neffects]
        t_stat[i] = M[1] / sqrt(rmean(M[2:end] .^ 2))
        NGenes[i] = size(ES, 1)
        if NGenes[i] > 1
            A = svdvals(ES) .^ 2
            d1 = length(A)
            d = d1 - 1
            beta_mean = 1 / d1
            beta_var = d / d1 / d1 / (d1 / 2 + 1)
            Fobs = (rsum(ES[:, 1] .^ 2) - A[d1]) / (A[1] - A[d1])
            Frb_mean = (rsum(A) * beta_mean - A[d1]) / (A[1] - A[d1])
            COV = fill(-beta_var / d, d1, d1)
            for k in 1:d1
                COV[k, k] = beta_var
            end
            Frb_var = (A' * COV * A) / (A[1] - A[d1])^2
            apb = Frb_mean * (1 - Frb_mean) / Frb_var - 1
            alpha = apb * Frb_mean
            beta = apb - alpha
            PMixed[i] = rpbeta(Fobs, alpha, beta; lower_tail=false)
        end
    end
    PValue = 2 .* rpt.(-abs.(t_stat), df_residual)
    PMixed[NGenes .== 1] = PValue[NGenes .== 1]
    tab = DataFrame(rownames=setnames, NGenes=NGenes, Direction=[t < 0 ? "Down" : "Up" for t in t_stat], PValue=PValue)
    if nsets > 1
        tab.FDR = p_adjust(PValue; method="BH")
        tab.PValue_Mixed = PMixed
        tab.FDR_Mixed = p_adjust(PMixed; method="BH")
    else
        tab.PValue_Mixed = PMixed
    end
    sort isa Bool && (sort = sort ? "directional" : "none")
    sort == "none" && return tab
    sort in ("directional", "mixed") || throw(ArgumentError("sort must be \"directional\", \"mixed\" or \"none\""))
    keys = sort == "directional" ? collect(zip(tab.PValue, -tab.NGenes, PMixed)) : collect(zip(PMixed, -tab.NGenes, tab.PValue))
    return tab[sortperm(keys; alg=Base.Sort.DEFAULT_STABLE, lt=isless), :]
end

"""
    fry(y::DGEList; index=nothing, design=nothing, contrast=size(design, 2), sort="directional")
    fry(fit::DGEGLM; index=nothing, ...)
    fry(y::AbstractMatrix; index=nothing, design, contrast=size(design, 2), gene_weights=nothing,
        standardize="posterior.sd", sort="directional", ID=...)

Fast self-contained gene set test (limma's `fry`, the limit of `roast`
with infinitely many rotations; for counts, edgeR's method on negative
binomial z-scores with `standardize = "none"`). `index` as for
[`camera`](@ref). Returns a DataFrame with `rownames` (set names),
`NGenes`, `Direction`, `PValue`, `PValue_Mixed` and, for several sets, the
FDRs.
"""
function fry(y::DGEList; index=nothing, design=nothing, contrast=nothing, sort="directional")
    if design === nothing
        g = droplevels!(categorical(collect(y.samples.group)))
        X, names = group_design(g)
        design = DataFrame(X, names)
    end
    D, cn = _design(design)
    contrast === nothing && (contrast = size(D, 2))
    z = zscoreDGE(y; design, contrast)
    return fry(z; index, design=D, contrast=contrast isa AbstractString ? findfirst(==(contrast), cn) : contrast,
               standardize="none", sort, ID=y.rownames)
end

function fry(fit::DGEGLM; index=nothing, design=nothing, contrast=nothing, sort="directional")
    D, cn = design === nothing ? (fit.design, fit.coef_names) : _design(design)
    contrast === nothing && (contrast = size(D, 2))
    z = zscoreDGE(fit; design=D, contrast)
    return fry(z; index, design=D, contrast=contrast isa AbstractString ? findfirst(==(contrast), cn) : contrast,
               standardize="none", sort, ID=fit.rownames)
end

function fry(y::AbstractMatrix{<:Real}; index=nothing, design, contrast=nothing, gene_weights=nothing,
             standardize="posterior.sd", sort="directional", ID=string.(1:size(y, 1)))
    Y = Matrix{Float64}(y)
    X, _ = _design(design)
    contrast === nothing && (contrast = size(X, 2))
    E = _lm_effects(Y, X, contrast)
    standardize = String(standardize)
    standardize in ("none", "residual.sd", "posterior.sd", "p2") || throw(ArgumentError("unknown standardize"))
    if standardize != "none"
        gq = gauss_quad_prob_uniform(128)
        df_residual = size(E, 2) - 1
        Eu2max = rsum((df_residual + 1) .* gq.nodes .^ df_residual .* rqchisq.(gq.nodes, 1) .* gq.weights)
        E2 = E .^ 2
        u2max = vec(maximum(E2; dims=2))
        s2_robust = ([rsum(view(E2, g, :)) for g in axes(E2, 1)] .- u2max) ./ (df_residual + 1 - Eu2max)
        if standardize == "p2"
            s2_robust = squeezeVar(s2_robust, 0.92 * df_residual).var_post
        elseif standardize == "posterior.sd"
            s2 = [rmean(view(E2, g, 2:size(E2, 2))) for g in axes(E2, 1)]
            fit = fitFDist(s2, df_residual)
            s2_robust = _squeezeVar(s2_robust, 0.92 * df_residual, fit.scale, fit.df2)
        end
        E = E ./ sqrt.(s2_robust)
    end
    setnames, sets = _gene_sets(index, ID)
    return _fry_effects(E, setnames, sets; gene_weights, sort)
end
