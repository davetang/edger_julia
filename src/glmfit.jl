# Port of edgeR 5.0.0: R/glmfit.R (glmFit), R/mglmOneWay.R (designAsFactor,
# mglmOneWay), R/mglmLevenberg.R, R/predFC.R, R/getDispersion.R, and from
# src/glm.c: fit_glm_mat, get_groups_from_design, fit_glm_oneway,
# fit_one_way_mat, get_one_way_fit, get_leven_start, fit_leven_vec; plus
# compute_xtwx from src/compute_apl.c and pred_fc_mat from src/pred_fc.c.
# Original authors: Davis McCarthy, Gordon Smyth, Yunshun Chen, Aaron Lun,
# Lizhong Chen. glmFit.default last modified 20 Nov 2026; mglmLevenberg
# 16 Sep 2024; mglmOneWay 24 Aug 2017.
#
# SPDX-License-Identifier: GPL-2.0-or-later

const LN2 = log(2)

# ---------------------------------------------------------------------------
# Design matrices

# Design as (matrix, column names or nothing). A DataFrame supplies names.
_design(design::AbstractMatrix{<:Real}) = (Matrix{Float64}(design), nothing)
_design(design::DataFrame) = (Matrix{Float64}(design), names(design))

"""
    group_design(group) -> (matrix, names)

R's `model.matrix(~group)`: an intercept plus one indicator column per level
after the first, named `"(Intercept)"`, `"group<level>"`, ...
"""
function group_design(group)
    g = droplevels!(categorical(collect(group)))
    lv = levels(g)
    X = hcat(ones(length(g)), [Float64(x == l) for x in g, l in lv[2:end]])
    return X, ["(Intercept)"; ["group$(l)" for l in lv[2:end]]]
end

"""
    designAsFactor(design)

A factor (here integer codes 1, 2, ...) identifying the distinct rows of a
design matrix, numbered in increasing order of a weighted row mean (edgeR's
`designAsFactor`).
"""
function designAsFactor(design::AbstractMatrix{<:Real})
    z = (exp(1) + pi) / 5
    rm = [rmean(design[i, j] * z^(j - 1) for j in axes(design, 2)) for i in axes(design, 1)]
    # factor() of doubles groups values by their 15-significant-digit labels
    key = round.(rm; sigdigits=15)
    u = sort(unique(key))
    return [searchsortedfirst(u, k) for k in key]
end

"""
    groups_from_design(design) -> (group, ngroups)

Libraries with identical design rows (within 1e-12) share a group; groups are
numbered in order of first appearance (edgeR's `get_groups_from_design`).
"""
function groups_from_design(design::AbstractMatrix{Float64})
    nlibs, ncoef = size(design)
    group = fill(0, nlibs)
    ngroups = 0
    for i in 1:nlibs
        group[i] == 0 || continue
        ngroups += 1
        group[i] = ngroups
        for j in i+1:nlibs
            group[j] == 0 || continue
            if all(abs(design[i, c] - design[j, c]) <= 1e-12 for c in 1:ncoef)
                group[j] = ngroups
            end
        end
    end
    return group, ngroups
end

# ---------------------------------------------------------------------------
# One-way layouts: a single-group fit per group (fit_one_way_mat)

function fit_one_way(y, offsets, disp, weights, group::Vector{Int}, ngroups::Int,
                     maxit::Integer, tol::Real, coef_start)
    ntag, nlib = size(y)
    members = [findall(==(g), group) for g in 1:ngroups]
    coef = Matrix{Float64}(undef, ntag, ngroups)
    conv = Matrix{Bool}(undef, ntag, ngroups)
    foreach_chunk(ntag) do rows
        ys, os, ds, wsub = (Vector{Float64}(undef, nlib) for _ in 1:4)
        for i in rows, g in 1:ngroups
            libs = members[g]
            k = length(libs)
            for (m, lib) in enumerate(libs)
                ys[m] = y[i, lib]
                os[m] = offsets[i, lib]
                ds[m] = disp[i, lib]
                wsub[m] = weights[i, lib]
            end
            start = coef_start === nothing ? NaN : coef_start[i, g]
            coef[i, g], conv[i, g] = glm_one_group(view(ys, 1:k), view(os, 1:k), view(ds, 1:k),
                                                   view(wsub, 1:k), maxit, tol, start)
        end
    end
    return coef, conv
end

function one_way_fitted(beta::AbstractMatrix, offsets, group::Vector{Int})
    ntag, nlib = size(offsets)
    return [exp(offsets[i, j] + beta[i, group[j]]) for i in 1:ntag, j in 1:nlib]
end

# ---------------------------------------------------------------------------
# General designs: Levenberg-damped Fisher scoring (glm.c)

"""
    leven_start(y, offsets, disp, weights, design, use_null) -> beta

Starting coefficients for the Levenberg fit (edgeR's `get_leven_start`).
`use_null` fits the weighted mean count/library-size ratio as if there were
no treatment effect; otherwise a weighted least-squares fit to the log counts.
LAPACK geqrf/ormqr/trtrs are used as in edgeR.
"""
function leven_start(y, offsets, disp, weights, design::Matrix{Float64}, use_null::Bool)
    ntag, nlib = size(y)
    ncoef = size(design, 2)
    beta = Matrix{Float64}(undef, ntag, ncoef)

    function solve!(i, A, tau, effects)
        LAPACK.ormqr!('L', 'T', A, tau, effects)
        LAPACK.trtrs!('U', 'N', 'N', view(A, 1:ncoef, 1:ncoef), view(effects, 1:ncoef))
        for c in 1:ncoef
            beta[i, c] = effects[c]
        end
    end

    # The QR of the design is computed once, but each chunk needs its own
    # copy: LAPACK's dorm2r writes to the diagonal of A while it works
    if use_null
        A0, tau0 = LAPACK.geqrf!(copy(design))
        foreach_chunk(ntag) do rows
            A = copy(A0)
            yrow, orow, drow, wrow, effects = (Vector{Float64}(undef, nlib) for _ in 1:5)
            for i in rows
                getrow!(yrow, y, i); getrow!(orow, offsets, i)
                getrow!(drow, disp, i); getrow!(wrow, weights, i)
                sum_weight = 0.0
                sum_exprs = 0.0
                for j in 1:nlib
                    curN = exp(orow[j])
                    curweight = wrow[j] * curN / (1 + drow[j] * curN)
                    sum_exprs += yrow[j] * curweight / curN
                    sum_weight += curweight
                end
                fill!(effects, log(sum_exprs / sum_weight))
                solve!(i, A, tau0, effects)
            end
        end
    else
        delta = min(maximum(y), 1 / 6)
        repeated = weights isa ExpandedMatrix && rowrepeated(weights)
        weighted(w) = [design[r, c] * sqrt(w[r]) for r in 1:nlib, c in 1:ncoef]
        A1, tau1 = repeated ? LAPACK.geqrf!(weighted(getrow!(Vector{Float64}(undef, nlib), weights, 1))) :
                   (nothing, nothing)
        foreach_chunk(ntag) do rows
            Ac = repeated ? copy(A1) : nothing
            yrow, orow, drow, wrow, effects = (Vector{Float64}(undef, nlib) for _ in 1:5)
            for i in rows
                getrow!(yrow, y, i); getrow!(orow, offsets, i)
                getrow!(drow, disp, i); getrow!(wrow, weights, i)
                local A, tau
                A, tau = repeated ? (Ac, tau1) : LAPACK.geqrf!(weighted(wrow))
                for j in 1:nlib
                    yrow[j] = log(max(delta, yrow[j])) - orow[j]
                end
                for j in 1:nlib
                    effects[j] = yrow[j] * sqrt(wrow[j])
                end
                solve!(i, A, tau, effects)
            end
        end
    end
    return beta
end

# mu = exp(design * beta + offset), via BLAS dgemv as in edgeR
function autofill!(mu::Vector{Float64}, design::Matrix{Float64}, beta::Vector{Float64}, offset::Vector{Float64})
    copyto!(mu, offset)
    BLAS.gemv!('N', 1.0, design, beta, 1.0, mu)
    mu .= exp.(mu)
    return mu
end

# Upper triangle of X'WX (edgeR's compute_xtwx)
function compute_xtwx!(out::Matrix{Float64}, X::Matrix{Float64}, W::Vector{Float64})
    nlib, nvar = size(X)
    (size(out, 1) >= nvar && size(out, 2) >= nvar && length(W) >= nlib) || throw(DimensionMismatch("compute_xtwx!"))
    @inbounds for c1 in 1:nvar, c2 in 1:c1
        s = 0.0
        for lib in 1:nlib
            s += X[lib, c1] * X[lib, c2] * W[lib]
        end
        out[c2, c1] = s
    end
    return out
end

struct LevenWork
    zwpt::Vector{Float64}
    drvt::Vector{Float64}
    dl::Vector{Float64}
    db::Vector{Float64}
    xtwx::Matrix{Float64}
    xtwc::Matrix{Float64}
    nbt::Vector{Float64}
    nmu::Vector{Float64}
end
LevenWork(nlib, ncoef) = LevenWork(zeros(nlib), zeros(nlib), zeros(ncoef), zeros(ncoef),
                                   zeros(ncoef, ncoef), zeros(ncoef, ncoef), zeros(ncoef), zeros(nlib))

"""
    fit_leven!(beta, mu, y, offset, disp, w, design, maxit, tol, work) -> (dev, iter, failed)

Fit one gene by Fisher scoring with Levenberg damping (edgeR's
`fit_leven_vec`), updating `beta` (starting values in, estimates out) and
`mu`. A gene with no counts gets `NaN` coefficients, zero fitted values and
zero deviance. As in edgeR, `iter` is `maxit + 1` when the limit is reached.
"""
function fit_leven!(beta::Vector{Float64}, mu::Vector{Float64}, y::Vector{Float64},
                    offset::Vector{Float64}, disp::Vector{Float64}, w::Vector{Float64},
                    design::Matrix{Float64}, maxit::Integer, tol::Real, ws::LevenWork)
    low_value = 1e-10
    one_millionth = 1e-6
    supremely_low_value = 1e-13
    ridiculously_low_value = 1e-100
    nlib, ncoef = size(design)
    (; zwpt, drvt, dl, db, xtwx, xtwc, nbt, nmu) = ws
    # the loops below index within these sizes (checked once here)
    (length(beta) == length(dl) == ncoef && length(mu) == length(y) == length(offset) == length(disp) ==
     length(w) == length(zwpt) == nlib) || throw(DimensionMismatch("fit_leven!: inconsistent sizes"))

    ymax = 0.0
    for v in y
        ymax = v > ymax ? v : ymax
    end
    if ymax < low_value
        fill!(beta, NaN)
        fill!(mu, 0.0)
        return (0.0, 0, false)
    end

    autofill!(mu, design, beta, offset)
    dev = nb_deviance_sum(y, mu, disp, w)
    max_info = -1.0
    lambda = 0.0
    iter = 0
    failed = false
    @inbounds while (iter += 1) <= maxit
        # Working weights, X'WX (the Fisher information) and the score dl
        for lib in 1:nlib
            cur_mu = mu[lib]
            denom = 1 + cur_mu * disp[lib]
            zwpt[lib] = cur_mu / denom * w[lib]
            drvt[lib] = (y[lib] - cur_mu) / denom * w[lib]
        end
        compute_xtwx!(xtwx, design, zwpt)
        for c in 1:ncoef
            s = 0.0
            for lib in 1:nlib
                s += drvt[lib] * design[lib, c]
            end
            dl[c] = s
            xtwx[c, c] > max_info && (max_info = xtwx[c, c])
        end
        if iter == 1
            lambda = max_info * one_millionth
            lambda < supremely_low_value && (lambda = supremely_low_value)
        end

        # Levenberg damping: shrink the step until the deviance does not increase
        lev = 0
        low_dev = false
        while true
            lev += 1
            while true
                for c1 in 1:ncoef
                    for c2 in 1:c1
                        xtwc[c2, c1] = xtwx[c2, c1]
                    end
                    xtwc[c1, c1] += lambda
                end
                _, info = LAPACK.potrf!('U', xtwc)
                info == 0 && break
                # Singular through fitted values heading to zero: damp harder
                lambda *= 10
                lambda <= 0 && (lambda = ridiculously_low_value)
            end
            copyto!(db, dl)
            LAPACK.potrs!('U', xtwc, db)
            for c in 1:ncoef
                nbt[c] = beta[c] + db[c]
            end
            autofill!(nmu, design, nbt, offset)
            ndev = nb_deviance_sum(y, nmu, disp, w)
            ndev / ymax < supremely_low_value && (low_dev = true)
            if ndev <= dev || low_dev
                copyto!(beta, nbt)
                copyto!(mu, nmu)
                dev = ndev
                break
            end
            lambda *= 2
            lambda <= 0 && (lambda = ridiculously_low_value)
            # Excessive damping: steps too small to be worth continuing
            if lambda / max_info > 1 / supremely_low_value
                failed = true
                break
            end
        end

        divergence = 0.0
        for c in 1:ncoef
            divergence += dl[c] * db[c]
        end
        (failed || low_dev || divergence < tol) && break
        # Deviance falling fast: take bigger steps
        lev == 1 && (lambda /= 10)
    end
    return (dev, iter, failed)
end

"""
    fit_glm(y, offsets, disp, weights, design, maxit, tol, coef_start)

edgeR's `fit_glm_mat`: fit a negative binomial GLM to every gene. A design
equivalent to a one-way layout is fitted group by group and mapped back to
the design's coefficients; anything else uses the Levenberg fitter.
"""
function fit_glm(y::AbstractMatrix, offsets, disp, weights, design::Matrix{Float64},
                 maxit::Integer, tol::Real, coef_start)
    ntag, nlib = size(y)
    ncoef = size(design, 2)
    coef = Matrix{Float64}(undef, ntag, ncoef)
    mu = Matrix{Float64}(undef, ntag, nlib)
    dev = Vector{Float64}(undef, ntag)
    iter = zeros(Int, ntag)
    failed = zeros(Bool, ntag)

    group, ngroups = groups_from_design(design)
    if ngroups == ncoef
        first_lib = [findfirst(==(g), group) for g in 1:ngroups]
        designunique = design[first_lib, :]
        start = coef_start === nothing ? nothing : Matrix{Float64}(coef_start) * designunique'
        gcoef, conv = fit_one_way(y, offsets, disp, weights, group, ngroups, maxit, tol, start)
        failed .= .!vec(all(conv; dims=2))
        mu .= one_way_fitted(gcoef, offsets, group)
        foreach_chunk(ntag) do rows
            yrow, drow, wrow = (Vector{Float64}(undef, nlib) for _ in 1:3)
            for i in rows
                dev[i] = nb_deviance_sum(getrow!(yrow, y, i), view(mu, i, :), getrow!(drow, disp, i),
                                         getrow!(wrow, weights, i))
            end
        end
        # Group means to design coefficients: solve designunique * X = gcoef'
        rhs = Matrix{Float64}(gcoef')
        LAPACK.gesv!(copy(designunique), rhs)
        coef .= rhs'
        return (coefficients=coef, fitted_values=mu, deviance=dev, iter=iter,
                failed=Vector{Bool}(failed), method="oneway")
    end

    beta = coef_start === nothing ? leven_start(y, offsets, disp, weights, design, true) :
           Matrix{Float64}(coef_start)
    foreach_chunk(ntag) do rows
        ws = LevenWork(nlib, ncoef)
        b = Vector{Float64}(undef, ncoef)
        yrow, orow, drow, wrow, murow = (Vector{Float64}(undef, nlib) for _ in 1:5)
        for i in rows
            getrow!(yrow, y, i); getrow!(orow, offsets, i)
            getrow!(drow, disp, i); getrow!(wrow, weights, i)
            for c in 1:ncoef
                b[c] = beta[i, c]
            end
            dev[i], iter[i], failed[i] = fit_leven!(b, murow, yrow, orow, drow, wrow, design, maxit, tol, ws)
            for c in 1:ncoef
                coef[i, c] = b[c]
            end
            for j in 1:nlib
                mu[i, j] = murow[j]
            end
        end
    end
    return (coefficients=coef, fitted_values=mu, deviance=dev, iter=iter,
            failed=Vector{Bool}(failed), method="levenberg")
end

# ---------------------------------------------------------------------------
# R-level fitting functions

"""
    mglmOneWay(y; design=nothing, group=nothing, dispersion=0, offset=0,
               weights=nothing, coef_start=nothing, maxit=50, tol=1e-10)

Fit negative binomial GLMs for a one-way layout by fitting each group
separately. The groups come from `group`, or the distinct rows of `design`
([`designAsFactor`](@ref)). Returns `(coefficients, fitted_values)`; the
coefficients are per group, or for `design`'s columns when `design` is not
simply a group indicator matrix.
"""
function mglmOneWay(y::AbstractMatrix{<:Real}; design=nothing, group=nothing, dispersion=0, offset=0,
                    weights=nothing, coef_start=nothing, maxit::Integer=50, tol::Real=1e-10)
    ngenes, nlibs = size(y)
    offsets = compress_offsets(y; offset)
    disp = compress_dispersions(y, dispersion)
    w = compress_weights(y, weights)

    if group === nothing
        codes = design === nothing ? fill(1, nlibs) : designAsFactor(design)
    else
        g = categorical(collect(group))
        codes = Int.(levelcode.(g))
    end
    ngroups = maximum(codes)    # levels are 1:ngroups
    design !== nothing && (design = Matrix{Float64}(design))

    designunique = nothing
    if design !== nothing
        size(design, 2) == ngroups || throw(ArgumentError("design matrix is not equivalent to a oneway layout"))
        designunique = design[[findfirst(==(k), codes) for k in 1:ngroups], :]
        # A plain group indicator matrix needs no back-transformation
        if count(==(1), designunique) == ngroups && count(==(0), designunique) == (ngroups - 1) * ngroups
            design = nothing
        end
        if design !== nothing && coef_start !== nothing
            coef_start = Matrix{Float64}(coef_start) * designunique'
        end
    end
    start = coef_start === nothing ? nothing : Matrix{Float64}(coef_start)
    beta, _ = fit_one_way(y, offsets, disp, w, codes, ngroups, maxit, tol, start)
    mu = one_way_fitted(beta, offsets, codes)
    design === nothing || (beta = Matrix((designunique \ beta')'))
    return (coefficients=beta, fitted_values=mu)
end

"""
    mglmLevenberg(y, design; dispersion=0, offset=0, weights=nothing,
                  coef_start=nothing, start_method="null", maxit=200, tol=1e-6)

Fit genewise negative binomial GLMs by Fisher scoring with Levenberg damping.
Starting values come from `coef_start`, or from a fit with no treatment
effect (`start_method="null"`) or a least-squares fit to the log counts
(`"y"`). Returns `(coefficients, fitted_values, deviance, iter, failed)`.
"""
function mglmLevenberg(y::AbstractMatrix{<:Real}, design::AbstractMatrix{<:Real}; dispersion=0, offset=0,
                       weights=nothing, coef_start=nothing, start_method="null",
                       maxit::Integer=200, tol::Real=1e-6)
    ngenes, nlibs = size(y)
    (nlibs == 0 || ngenes == 0) && throw(ArgumentError("no data"))
    check_counts(y)
    design = Matrix{Float64}(design)
    all(isfinite, design) || throw(ArgumentError("all entries of design matrix must be finite and non-missing"))
    offsets = compress_offsets(y; offset)
    disp = compress_dispersions(y, dispersion)
    w = compress_weights(y, weights)

    if size(design, 2) == 0
        mu = Matrix{Float64}(exp.(offsets))
        return (coefficients=zeros(ngenes, 0), fitted_values=mu,
                deviance=nbinomDeviance(y, mu; dispersion=disp, weights=w),
                iter=zeros(Int, ngenes), failed=fill(false, ngenes))
    end

    beta = if coef_start === nothing
        String(start_method) in ("null", "y") || throw(ArgumentError("start_method must be \"null\" or \"y\""))
        leven_start(y, offsets, disp, w, design, String(start_method) == "null")
    else
        Matrix{Float64}(coef_start)
    end

    nc = size(design, 2)
    coef = Matrix{Float64}(undef, ngenes, nc)
    mu = Matrix{Float64}(undef, ngenes, nlibs)
    dev = Vector{Float64}(undef, ngenes)
    iter = Vector{Int}(undef, ngenes)
    failed = Vector{Bool}(undef, ngenes)
    ws = LevenWork(nlibs, nc)
    yrow, orow, drow, wrow, murow = (Vector{Float64}(undef, nlibs) for _ in 1:5)
    b = Vector{Float64}(undef, nc)
    for i in 1:ngenes
        getrow!(yrow, y, i); getrow!(orow, offsets, i)
        getrow!(drow, disp, i); getrow!(wrow, w, i)
        b .= view(beta, i, :)
        dev[i], iter[i], failed[i] = fit_leven!(b, murow, yrow, orow, drow, wrow, design, maxit, tol, ws)
        coef[i, :] .= b
        mu[i, :] .= murow
    end
    return (coefficients=coef, fitted_values=mu, deviance=dev, iter=iter, failed=failed)
end

# ---------------------------------------------------------------------------
# glmFit

"""
    DGEGLM

A fitted negative binomial GLM for every gene (edgeR's `DGEGLM`), returned by
[`glmFit`](@ref). Fields follow edgeR with `.` replaced by `_`:
`coefficients` (natural log scale, shrunk by `prior_count`),
`unshrunk_coefficients`, `fitted_values`, `deviance`, `iter`, `failed`,
`method` (`"oneway"` or `"levenberg"`), `counts`, `df_residual`, `design`,
`coef_names` (design column names, if known), `offset`, `dispersion`,
`weights`, `prior_count`, `samples`, `genes`, `rownames`, `colnames`,
`AveLogCPM`.

A fit from [`glmQLFit`](@ref) also has the quasi-likelihood fields
`df_prior`, `s2_post` and `s2_prior` (the empirical Bayes prior degrees of
freedom, posterior and prior QL dispersions), and either `df_residual_adj`,
`deviance_adj` and `average_ql_dispersion` (the default method) or
`df_residual_zeros` (`legacy = true`). Unused fields are `nothing`.
"""
mutable struct DGEGLM
    coefficients::Matrix{Float64}
    unshrunk_coefficients::Union{Nothing,Matrix{Float64}}
    fitted_values::Matrix{Float64}
    deviance::Vector{Float64}
    iter::Vector{Int}
    failed::Vector{Bool}
    method::String
    counts::Union{Nothing,Matrix{Float64}}
    df_residual::Vector{Float64}
    design::Matrix{Float64}
    coef_names::Union{Nothing,Vector{String}}
    offset::AbstractMatrix{Float64}
    dispersion::Union{Float64,Vector{Float64},Matrix{Float64}}
    weights::Union{Nothing,AbstractMatrix{Float64}}
    prior_count::Float64
    samples::Union{Nothing,DataFrame}
    genes::Union{Nothing,DataFrame}
    rownames::Vector{String}
    colnames::Vector{String}
    AveLogCPM::Union{Nothing,Vector{Float64}}
    # Quasi-likelihood (glmQLFit)
    df_residual_zeros::Union{Nothing,Vector{Float64}}
    df_residual_adj::Union{Nothing,Vector{Float64}}
    deviance_adj::Union{Nothing,Vector{Float64}}
    average_ql_dispersion::Union{Nothing,Float64}
    df_prior::Union{Nothing,Float64,Vector{Float64}}
    s2_post::Union{Nothing,Vector{Float64}}
    s2_prior::Union{Nothing,Float64,Vector{Float64}}
end

Base.size(fit::DGEGLM) = size(fit.fitted_values)
Base.size(fit::DGEGLM, d::Integer) = size(fit.fitted_values, d)
Base.copy(fit::DGEGLM) = DGEGLM((getfield(fit, f) for f in fieldnames(DGEGLM))...)
Base.show(io::IO, fit::DGEGLM) =
    print(io, "DGEGLM(", size(fit, 1), " genes × ", size(fit, 2), " samples, ", size(fit.design, 2), " coefficients)")

"""
    getDispersion(y::DGEList)

The most gene-specific dispersion stored in `y`: tagwise, else trended, else
common, else `nothing`.
"""
function getDispersion(y::DGEList)
    y.tagwise_dispersion === nothing || return y.tagwise_dispersion
    y.trended_dispersion === nothing || return y.trended_dispersion
    return y.common_dispersion
end

"""
    glmFit(y::DGEList; design=nothing, dispersion=nothing, prior_count=0.125, start=nothing)
    glmFit(counts; design=nothing, dispersion, offset=nothing, lib_size=nothing,
           weights=nothing, prior_count=0.125, start=nothing)

Fit a negative binomial GLM to each gene. Returns a [`DGEGLM`](@ref).

- `design`: a matrix, or a `DataFrame` whose column names name the
  coefficients. For a `DGEList` it defaults to `~group` (intercept plus
  group indicators, `"(Intercept)"`, `"groupB"`, ...), or intercept-only for
  one group; for a matrix, intercept-only.
- `dispersion`: scalar, one value per gene or a matrix. For a `DGEList` it
  defaults to [`getDispersion`](@ref).
- `offset` (log library sizes, per sample or a matrix) takes precedence over
  `lib_size`; both default to the column sums. A `DGEList` uses
  [`getOffset`](@ref) and its `weights`.
- `prior_count`: coefficients are computed after adding this many
  library-size-scaled counts, which shrinks fold changes for low counts; the
  unshrunk estimates are kept in `unshrunk_coefficients`.
"""
function glmFit(y::DGEList; design=nothing, dispersion=nothing, prior_count::Real=0.125, start=nothing)
    if design === nothing
        g = droplevels!(categorical(collect(y.samples.group)))
        if length(levels(g)) > 1
            X, names = group_design(g)
            design = DataFrame(X, names)
        end
    end
    dispersion === nothing && (dispersion = getDispersion(y))
    dispersion === nothing && throw(ArgumentError("No dispersion values found in DGEList object."))
    alc = y.AveLogCPM === nothing ? aveLogCPM(y) : y.AveLogCPM
    fit = glmFit(y.counts; design, dispersion, offset=getOffset(y), weights=y.weights,
                 prior_count, start, rownames=y.rownames, colnames=y.colnames)
    fit.samples = y.samples
    fit.genes = y.genes
    fit.AveLogCPM = alc
    return fit
end

function glmFit(y::AbstractMatrix{<:Real}; design=nothing, dispersion=nothing, offset=nothing, lib_size=nothing,
                weights=nothing, prior_count::Real=0.125, start=nothing,
                rownames=nothing, colnames=nothing)
    ntag, nlib = size(y)

    # Design
    if design === nothing
        X, coef_names = ones(nlib, 1), ["Intercept"]
    else
        X, coef_names = _design(design)
        size(X, 1) == nlib || throw(DimensionMismatch("nrow(design) disagrees with ncol(y)"))
        ne = nonEstimable(X; colnames=coef_names)
        ne === nothing || throw(ArgumentError("Design matrix not of full rank. The following coefficients not estimable:\n" * join(ne, " ")))
    end

    # Dispersion
    dispersion === nothing && throw(ArgumentError("No dispersion values provided."))
    any(x -> ismissing(x) || isnan(x), dispersion) && throw(ArgumentError("NA dispersions not allowed"))
    if dispersion isa AbstractMatrix
        size(dispersion) == size(y) || throw(DimensionMismatch("Dimensions of dispersion don't agree with dimensions of y"))
        dispersion = Matrix{Float64}(dispersion)
    elseif dispersion isa AbstractVector && length(dispersion) != 1
        length(dispersion) == ntag || throw(DimensionMismatch("dispersion has wrong length. As a vector, it should agree with nrow(y)"))
        dispersion = Vector{Float64}(dispersion)
    else
        dispersion = Float64(only(dispersion))
    end
    disp = compress_dispersions(y, dispersion)

    # Offset and library sizes
    if offset !== nothing && !(offset isa ExpandedMatrix)
        if offset isa AbstractMatrix
            size(offset) == size(y) || throw(DimensionMismatch("Dimensions of offset don't agree with dimensions of y"))
        else
            length(offset) in (1, nlib) || throw(DimensionMismatch("offset has wrong length. As a vector, it should agree with ncol(y)"))
        end
    end
    if lib_size !== nothing
        length(lib_size) in (1, nlib) || throw(DimensionMismatch("lib_size has wrong length, should agree with ncol(y)"))
    end
    offsets = compress_offsets(y; offset, lib_size)
    w = compress_weights(y, weights)

    fit = fit_glm(y, offsets, disp, w, X, 250, 1e-6, start)
    coefficients = fit.coefficients
    unshrunk = nothing
    if prior_count > 0
        unshrunk = coefficients
        coefficients = pred_fc(y, offsets, prior_count, disp, w, X)
    end

    return DGEGLM(coefficients, unshrunk, fit.fitted_values, fit.deviance, fit.iter, fit.failed,
                  fit.method, Matrix{Float64}(y), fill(Float64(nlib - size(X, 2)), ntag), X,
                  coef_names, offsets, dispersion, weights === nothing ? nothing : w,
                  Float64(prior_count), nothing, nothing,
                  rownames === nothing ? string.(1:ntag) : String.(rownames),
                  colnames === nothing ? ["Sample$j" for j in 1:nlib] : String.(colnames),
                  nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing)
end

# edgeR's pred_fc_mat: add library-size-scaled prior counts (per gene, as a
# matrix), refit, and return natural-log coefficients.
function pred_fc(y, offsets, prior_count, disp, w, design)
    priors = compress_prior(y, prior_count)
    nr, nc = size(y)
    yy = Matrix{Float64}(y)
    adjoff = Matrix{Float64}(undef, nr, nc)
    pptr = Vector{Float64}(undef, nc)
    optr = Vector{Float64}(undef, nc)
    for i in 1:nr
        compute_offsets!(pptr, optr, priors, offsets, i, true, true)
        for j in 1:nc
            yy[i, j] += pptr[j]
            adjoff[i, j] = optr[j]
        end
    end
    return fit_glm(yy, expand(adjoff, nr, nc; byrow=true), disp, w, design, 250, 1e-6, nothing).coefficients
end

"""
    predFC(y; design, prior_count=0.125, offset=nothing, dispersion=0, weights=nothing)

Log2 fold changes (coefficients on the log2 scale) shrunk towards zero by
adding `prior_count` library-size-scaled counts before fitting. For a
`DGEList`, `offset` and `dispersion` default to the object's (dispersion 0,
with a message, if it has none).
"""
function predFC(y::DGEList; design, prior_count::Real=0.125, offset=nothing, dispersion=nothing, weights=nothing)
    offset === nothing && (offset = getOffset(y))
    dispersion === nothing && (dispersion = getDispersion(y))
    if dispersion === nothing
        dispersion = 0
        @info "dispersion set to zero"
    end
    return predFC(y.counts; design, prior_count, offset, dispersion, weights)
end

function predFC(y::AbstractMatrix{<:Real}; design, prior_count::Real=0.125, offset=nothing, dispersion=0, weights=nothing)
    out = addPriorCount(y; offset, prior_count)
    g = glmFit(out.y; design, offset=out.offset, dispersion, prior_count=0, weights)
    return g.coefficients ./ LN2
end
