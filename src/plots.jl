# SPDX-License-Identifier: GPL-2.0-or-later
#
# The numbers behind edgeR's plots: plotMDS (limma's plotMDS.default and
# edgeR's plotMDS.DGEList), plotMD, plotBCV, plotQLDisp, plotSmear and
# maPlot, plotSpliceDGE and limma's plotSplice. Each returns what R draws
# (coordinates, highlighted points, titles and axis labels); drawing is left
# to a plotting package.

"""
    MDS

Multidimensional scaling of libraries, from [`plotMDS`](@ref) (limma's `MDS`
class): `eigen_values` and `eigen_vectors` of the double-centred matrix
`distance_matrix_squared` (its name follows limma: it holds the centred
squared distances), `var_explained` (each dimension's share of the
positive eigenvalues), the plotted dimensions `dim_plot` and their
coordinates `x` and `y`, `top`, `gene_selection`, `axislabel` and the
library `labels`.
"""
mutable struct MDS
    eigen_values::Vector{Float64}
    eigen_vectors::Matrix{Float64}
    var_explained::Vector{Float64}
    dim_plot::Tuple{Int,Int}
    distance_matrix_squared::Matrix{Float64}
    top::Int
    gene_selection::String
    axislabel::String
    x::Vector{Float64}
    y::Vector{Float64}
    labels::Vector{String}
end

Base.show(io::IO, m::MDS) =
    print(io, "MDS(", length(m.x), " libraries, dimensions ", m.dim_plot, ", ", m.axislabel, ")")

function _check_dim_plot(dim_plot)
    d = unique(Int.(collect(dim_plot)))
    length(d) == 2 || throw(ArgumentError("dim_plot must specify two dimensions to plot"))
    maximum(d) >= 2 || throw(ArgumentError("Need at least two dim_plot"))
    return (d[1], d[2])
end

# Coordinates of the plotted dimensions
function _mds_xy!(m::MDS)
    lambda = max.(m.eigen_values, 0.0)
    xy = map(m.dim_plot) do i
        lambda[i] < 1e-13 && @warn "dimension $i is degenerate or all zero"
        m.eigen_vectors[:, i] .* sqrt(lambda[i])
    end
    m.x, m.y = xy
    return m
end

# Classical scaling of a matrix of squared distances (lower triangle filled)
function _mds(dd::Matrix{Float64}, dim_plot, top, gene_selection, axislabel, labels)
    dd = dd + dd'
    rm = [rmean(view(dd, i, :)) for i in axes(dd, 1)]
    mrm = rmean(rm)
    dd = (dd .- rm)' .- (rm .- mrm)
    # R's eigen(symmetric = TRUE): LAPACK dsyevr on the lower triangle, then
    # the eigenvalues in decreasing order
    vals, vecs = LAPACK.syevr!('V', 'A', 'L', -dd ./ 2, 0.0, 0.0, 0, 0, 0.0)
    vals, vecs = reverse(vals), vecs[:, end:-1:1]
    lambda = max.(vals, 0.0)
    m = MDS(vals, vecs, lambda ./ rsum(lambda), dim_plot, dd, top, gene_selection, axislabel,
            Float64[], Float64[], labels)
    return _mds_xy!(m)
end

"""
    plotMDS(x::AbstractMatrix; top=500, dim_plot=(1, 2), gene_selection="pairwise", labels=nothing)
    plotMDS(y::DGEList; top=500, dim_plot=(1, 2), gene_selection="pairwise", prior_count=2)
    plotMDS(mds::MDS; dim_plot)

Multidimensional scaling of the libraries (columns), as limma's and edgeR's
`plotMDS(..., plot = FALSE)`: the distance between two libraries is the
root mean square of the `top` largest log-fold-changes between them.
`gene_selection = "pairwise"` picks the top genes for each pair,
`"common"` uses the `top` most variable genes for every pair (then the
result is principal components analysis). A `DGEList` is converted to
log-CPM with `prior_count` first ([`cpm`](@ref)). Rows of a matrix with
missing or infinite values are dropped. Returns an [`MDS`](@ref); the third
form recomputes its coordinates for other dimensions.

edgeR's older `method = "bcv"`, which edgeR plans to remove, is not ported.
"""
function plotMDS(x::AbstractMatrix{<:Real}; top::Integer=500, dim_plot=(1, 2), gene_selection="pairwise",
                 labels=nothing)
    x = Matrix{Float64}(x)
    nsamples = size(x, 2)
    nsamples < 3 && throw(ArgumentError("Only $nsamples columns of data: need at least 3"))
    bad = [!all(isfinite, view(x, i, :)) for i in axes(x, 1)]
    any(bad) && (x = x[.!bad, :])
    nprobes = size(x, 1)
    top = min(top, nprobes)
    labels = labels === nothing ? string.(1:nsamples) : String[string(l) for l in labels]
    length(labels) == nsamples || throw(DimensionMismatch("need one label per column"))
    dim_plot = _check_dim_plot(dim_plot)
    ndim = maximum(dim_plot)
    nsamples < ndim && throw(ArgumentError("ndim is greater than number of samples"))
    nprobes < ndim && throw(ArgumentError("ndim is greater than number of rows of data"))
    gene_selection = String(gene_selection)
    gene_selection in ("pairwise", "common") || throw(ArgumentError("gene_selection must be \"pairwise\" or \"common\""))

    dd = zeros(nsamples, nsamples)
    if gene_selection == "pairwise"
        # Mean of the top squared differences for each pair of libraries
        d2 = Vector{Float64}(undef, nprobes)
        for i in 2:nsamples, j in 1:i-1
            d2 .= (view(x, :, i) .- view(x, :, j)) .^ 2
            partialsort!(d2, nprobes-top+1:nprobes)
            dd[i, j] = rmean(view(d2, nprobes-top+1:nprobes))
        end
        axislabel = "Leading logFC dim"
    else
        # The same genes, the most variable, for every pair
        if nprobes > top
            s = [(rm = rmean(view(x, g, :)); rmean((view(x, g, :) .- rm) .^ 2)) for g in 1:nprobes]
            x = x[r_order(s; decreasing=true)[1:top], :]
        end
        for i in 2:nsamples, j in 1:i-1
            dd[i, j] = rmean((view(x, :, i) .- view(x, :, j)) .^ 2)
        end
        axislabel = "Principal Component"
    end
    return _mds(dd, dim_plot, top, gene_selection, axislabel, labels)
end

function plotMDS(y::DGEList; top::Integer=500, dim_plot=(1, 2), gene_selection="pairwise", method="logFC",
                 prior_count::Real=2)
    lowercase(String(method)) == "logfc" ||
        throw(ArgumentError("only method = \"logFC\" is ported (edgeR plans to remove \"bcv\")"))
    return plotMDS(cpm(y; log=true, prior_count); top, dim_plot, gene_selection, labels=y.colnames)
end

function plotMDS(mds::MDS; dim_plot)
    dim_plot = _check_dim_plot(dim_plot)
    m = MDS((getfield(mds, f) for f in fieldnames(MDS))...)
    dim_plot == m.dim_plot && return m
    m.dim_plot = dim_plot
    return _mds_xy!(m)
end

# The genes' Status column, which edgeR's plotMD uses to highlight points
_status(genes) = genes !== nothing && hasproperty(genes, :Status) ? genes.Status : nothing

"""
    plotMD(y::DGEList; column=1, prior_count=3, zero_weights=false, status)
    plotMD(fit::DGEGLM; column=size(fit.coefficients, 2), coef=nothing, zero_weights=false, status)
    plotMD(lrt::DGELRT; contrast=1, adjust_method="BH", p_value=0.05, status)
    plotMD(et::DGEExact; adjust_method="BH", p_value=0.05, status)

The mean-difference (MA) plot of edgeR's `plotMD`, as a named tuple `(x, y,
status, xlab, ylab, main)`:

- `DGEList`: log-CPM of library `column` (a number or name) against the
  average of the other libraries, `y` their difference and `x` their mean.
- `DGEGLM`: coefficient `column` (or `coef`) against `AveLogCPM`.
- `DGELRT`, `DGEExact`: `logFC` against `logCPM`; for a test of several
  coefficients, logFC column `contrast`.

`status` (for highlighting) defaults to `genes.Status` if present; for test
results it is then [`decideTests`](@ref). Unless `zero_weights = true`,
points whose weight in library `column` is zero or missing get `NaN`.
"""
function plotMD(y::DGEList; column=1, prior_count::Real=3, zero_weights::Bool=false, status=_status(y.genes))
    nlib = size(y, 2)
    nlib < 2 && throw(ArgumentError("Need at least two columns"))
    column = _column_index(column, y.colnames)
    logCPM = cpm(y; log=true, prior_count)
    others = setdiff(1:nlib, column)
    ave = [rmean(view(logCPM, g, others)) for g in axes(logCPM, 1)]
    diff = logCPM[:, column] .- ave
    mean = (logCPM[:, column] .+ ave) ./ 2
    if !zero_weights && y.weights !== nothing
        w = y.weights[:, column]
        diff[isnan.(w).|(w.<=0)] .= NaN
    end
    return (x=mean, y=diff, status, xlab="Average log CPM (this sample and others)",
            ylab="log-ratio (this sample vs others)", main=y.colnames[column])
end

function _column_index(column, names)
    column isa Integer && return Int(column)
    j = findfirst(==(String(column)), names)
    j === nothing && throw(ArgumentError("column $(repr(column)) not found"))
    return j
end

function plotMD(fit::DGEGLM; column=size(fit.coefficients, 2), coef=nothing, zero_weights::Bool=false,
                status=_status(fit.genes))
    coef === nothing || (column = coef)
    fit.AveLogCPM === nothing && throw(ArgumentError("AveLogCPM component is absent."))
    cn = fit.coef_names === nothing ? string.(1:size(fit.coefficients, 2)) : fit.coef_names
    column = _column_index(column, cn)
    logFC = fit.coefficients[:, column]
    if !zero_weights && fit.weights !== nothing
        # as edgeR: the weights of library `column`, though `column` counts
        # coefficients
        w = fit.weights[:, column]
        logFC[isnan.(w).|(w.<=0)] .= NaN
    end
    return (x=fit.AveLogCPM, y=logFC, status, xlab="Average log CPM", ylab="log-fold-change", main=cn[column])
end

function plotMD(lrt::DGELRT; contrast::Integer=1, adjust_method="BH", p_value::Real=0.05,
                status=_status(lrt.fit.genes))
    table = lrt.table
    status === nothing && (status = decideTests(lrt; adjust_method, p_value))
    main = lrt.comparison isa Vector ? join(lrt.comparison, " ") : lrt.comparison
    if hasproperty(table, :logFC)
        logFC = table.logFC
    else
        cols = filter(c -> startswith(c, "logFC"), names(table))
        1 <= contrast <= length(cols) || throw(ArgumentError("Selected contrast does not exist."))
        logFC = table[!, cols[contrast]]
        main = "Contrast " * replace(cols[contrast], r"^logFC_" => "")
    end
    return (x=table.logCPM, y=logFC, status, xlab="Average log CPM", ylab="log-fold-change", main)
end

function plotMD(et::DGEExact; adjust_method="BH", p_value::Real=0.05, status=_status(et.genes))
    status === nothing && (status = decideTests(et; adjust_method, p_value))
    return (x=et.table.logCPM, y=et.table.logFC, status, xlab="Average log CPM", ylab="log-fold-change",
            main=et.comparison[2] * " vs " * et.comparison[1])
end

"""
    plotBCV(y::DGEList)

The biological coefficient of variation (square root of the dispersion)
against average log-CPM, as edgeR's `plotBCV` draws it: a named tuple
`(A, tagwise, common, trended, xlab, ylab)`. `A` is `y.AveLogCPM` or
computed from the counts and offset; `tagwise` and `trended` are per gene in
the order of `A` (`nothing` if absent), `common` a number or `nothing`.
"""
function plotBCV(y::DGEList)
    A = y.AveLogCPM === nothing ? aveLogCPM(y.counts; offset=getOffset(y)) : y.AveLogCPM
    getDispersion(y) === nothing && throw(ArgumentError("No dispersions to plot"))
    bcv(d) = d === nothing ? nothing : sqrt.(d)
    return (A=A, tagwise=bcv(y.tagwise_dispersion), common=bcv(y.common_dispersion),
            trended=bcv(y.trended_dispersion), xlab="Average log CPM", ylab="Biological coefficient of variation")
end

"""
    plotQLDisp(fit::DGEGLM)

The quasi-likelihood dispersions of a [`glmQLFit`](@ref) fit on the
quarter-root scale, as edgeR's `plotQLDisp` draws them: a named tuple
`(x, y, squeezed, trend, xlab, ylab)` with `x` the average log-CPM, `y` the
raw dispersions (mean deviances; 0 where there are no residual degrees of
freedom), `squeezed` the posterior ones and `trend` the prior (a number or
one value per gene). `x` and `y` are what R's `plotQLDisp` returns.
"""
function plotQLDisp(fit::DGEGLM)
    fit.s2_post === nothing && throw(ArgumentError("need to run glmQLFit before plotQLDisp"))
    A = fit.AveLogCPM === nothing ? aveLogCPM(fit) : fit.AveLogCPM
    if fit.df_residual_zeros === nothing
        df, dev = fit.df_residual_adj, fit.deviance_adj
    else
        df, dev = fit.df_residual_zeros, fit.deviance
    end
    s2 = dev ./ df
    s2[df.<1e-8] .= 0
    quarter(v) = sqrt.(sqrt.(v))
    return (x=A, y=quarter(s2), squeezed=quarter(fit.s2_post), trend=quarter(fit.s2_prior),
            xlab="Average Log2 CPM", ylab="Quarter-Root Mean Deviance")
end

# Uniform draws on (0, 1): R's runif() stream replayed from `jitter` (a
# vector, or a function of n), or Julia's random numbers
function _uniforms(n, jitter, rng)
    jitter === nothing && return rand(rng, n)
    u = jitter isa Function ? jitter(n) : jitter
    length(u) == n || throw(DimensionMismatch("jitter must supply $n uniforms"))
    return Float64.(u)
end

"""
    maPlot(x, y; logAbundance=nothing, logFC=nothing, normalize=false, smearWidth=1,
           lowess=false, jitter=nothing, rng=Random.default_rng())

edgeR's `maPlot(..., plot.it = FALSE)`: `A` (average log abundance) and `M`
(log-fold-change) from the abundances `x` and `y` of two groups, or given
directly as `logAbundance` and `logFC` (then `x` and `y` are ignored).
Genes with zero counts (`w`) are smeared to the left of the others, over a
band `smearWidth` wide; outlying fold changes (`v`) are pulled in. Returns
`(A, M, w, v)`, plus the fitted `lowess` curve `(x, y)` when
`lowess = true`.

The smearing is random: R uses `runif()`. Pass `jitter`, uniforms on (0, 1)
(a vector, or a function giving `n` of them), to replay R's draws.
"""
function maPlot(x, y; logAbundance=nothing, logFC=nothing, normalize::Bool=false, smearWidth::Real=1,
                lowess::Bool=false, jitter=nothing, rng=Random.default_rng())
    if logAbundance !== nothing && logFC !== nothing
        A = Float64.(collect(logAbundance))
        M = Float64.(collect(logFC))
        w = A .< -25 + log2(1e6)                  # logCPM instead of logConc
        if any(w)
            shift = maximum(abs.(M[w])) - maximum(abs.(M[.!w]))
            A[w] .= minimum(A[.!w]) .- (0 .+ (smearWidth - 0) .* _uniforms(count(w), jitter, rng))
            M[w] .= sign.(M[w]) .* (abs.(M[w]) .- shift)
        end
    else
        x = Float64.(collect(x))
        y = Float64.(collect(y))
        if normalize
            x = x ./ rsum(x)
            y = y ./ rsum(y)
        end
        A = (log2.(x) .+ log2.(y)) ./ 2
        M = log2.(y) .- log2.(x)
        w = (x .== minimum(x)) .| (y .== minimum(y))
        if any(w)
            A[w] .= minimum(A[.!w]) .- (0 .+ (smearWidth - 0) .* _uniforms(count(w), jitter, rng))
            M[w] .= log2.(y[w] .+ minimum(y[.!w])) .- log2.(x[w] .+ minimum(x[.!w]))
        end
    end
    range = rquantile(M, 0.95) - rquantile(M, 0.05)
    med = rmedian(M)
    v = (M .< med - 5range) .| (M .> med + 5range)
    any(v) && (M[v] .= sign.(M[v]) .* (maximum(abs.(M[.!v])) + 0.5range))
    out = (A=A, M=M, w=w, v=v)
    if lowess
        keep = A .> minimum(A[.!(w .| v)]) + 1
        out = merge(out, (lowess=EdgeR.lowess(A[keep], M[keep]; f=1 / 4),))
    end
    return out
end

"""
    plotSmear(y::DGEList; pair=nothing, de_tags=nothing, smearWidth=0.5, lowess=false, jitter, rng)
    plotSmear(lrt::Union{DGELRT,DGEExact}; de_tags=nothing, smearWidth=0.5, lowess=false, jitter, rng)

edgeR's `plotSmear`: the [`maPlot`](@ref) of two groups of a `DGEList`
(`pair`, by default the first two levels of `group`; their average CPMs) or
of a test result's `logFC` against `logCPM`. Returns maPlot's `(A, M, w, v)`
plus `de_tags`, the indices of the genes to highlight (`de_tags` may be gene
names or indices), and `xlab`, `ylab`.
"""
function plotSmear(y::DGEList; pair=nothing, de_tags=nothing, smearWidth::Real=0.5, lowess::Bool=false,
                   jitter=nothing, rng=Random.default_rng())
    group = y.samples.group
    levs = levels(group)
    length(levs) == 1 && throw(ArgumentError("Cannot produce an MA-plot with only one group. The one group defined is: $(levs[1])"))
    pair = pair === nothing ? levs[1:2] : String[string(p) for p in pair]
    all(in(levs), pair) || throw(ArgumentError("At least one element of given pair is not a group.\n Groups are: " * join(levs, " ")))
    length(pair) == 2 || throw(ArgumentError("pair must name two groups"))
    lib = y.samples.lib_size .* y.samples.norm_factors
    ave(cols) = [1e6 * rmean(view(y.counts, g, cols) ./ view(lib, cols)) for g in axes(y.counts, 1)]
    c1 = findall(==(pair[1]), String.(group))
    c2 = findall(==(pair[2]), String.(group))
    out = maPlot(ave(c1), ave(c2); smearWidth, lowess, jitter, rng)
    return merge(out, (de_tags=_match_tags(de_tags, y.rownames), xlab="Average logCPM",
                       ylab="logFC : " * pair[2] * "-" * pair[1]))
end

function plotSmear(lrt::Union{DGELRT,DGEExact}; de_tags=nothing, smearWidth::Real=0.5, lowess::Bool=false,
                   jitter=nothing, rng=Random.default_rng())
    t = lrt.table
    hasproperty(t, :logFC) || throw(ArgumentError("table has no logFC column: a smear plot needs a test of a single coefficient"))
    out = maPlot(nothing, nothing; logAbundance=t.logCPM, logFC=t.logFC, smearWidth, lowess, jitter, rng)
    return merge(out, (de_tags=_match_tags(de_tags, t.rownames), xlab="Average logCPM", ylab="logFC"))
end

function _match_tags(tags, names)
    tags === nothing && return Int[]
    eltype(tags) <: Integer && return collect(Int, tags)
    index = Dict(n => i for (i, n) in Iterators.reverse(collect(enumerate(names))))
    return [index[t] for t in string.(tags) if haskey(index, t)]
end

# Point sizes for highlighted exons: 1.5, or scaled to [1, 2] by |log10 FDR|
function _fdr_cex(fdr)
    length(fdr) == 1 && return [1.5]
    a = abs.(log10.(fdr))
    lo, hi = extrema(a)
    hi == lo && return fill(1.5, length(fdr))
    return (a .- lo) ./ (hi - lo) .* (2 - 1) .+ 1
end

function _splice_gene(gene_genes, genecolname, p, geneid, rank)
    if geneid === nothing
        i = rank == 1 ? _which_min(p) : r_order(p)[rank]
        return i, string(gene_genes[i, genecolname])
    end
    geneid = string(geneid)
    i = findfirst(==(geneid), string.(gene_genes[!, genecolname]))
    i === nothing && throw(ArgumentError("geneid $geneid not found"))
    return i, geneid
end

# R's which.min: the first minimum, ignoring NaN
function _which_min(p)
    i = 0
    for k in eachindex(p)
        isnan(p[k]) && continue
        (i == 0 || p[k] < p[i]) && (i = k)
    end
    i == 0 && throw(ArgumentError("no gene has a p-value"))
    return i
end

"""
    plotSpliceDGE(lrt::DiffSpliceDGE; geneid=nothing, genecolname=nothing, rank=1, FDR=0.05)

The exons of one gene from [`diffSpliceDGE`](@ref), as edgeR's
`plotSpliceDGE` draws them: the gene `geneid`, or the one ranked `rank` by
Simes' p-value. Returns `(gene, exons, y, exon_id, marked, cex, xlab, ylab,
main)`: `exons` are the gene's rows of `lrt.genes`, `y` their
log-fold-changes against the gene, `exon_id` the exon labels (`nothing`
without `exonid`), and `marked` (positions among the gene's exons) with
point sizes `cex` the exons significant at `FDR`, as edgeR marks them when
exon IDs are known.
"""
function plotSpliceDGE(lrt::DiffSpliceDGE; geneid=nothing, genecolname=nothing, rank::Integer=1, FDR::Real=0.05)
    genecolname = genecolname === nothing ? lrt.genecolname : String(genecolname)
    i, geneid = _splice_gene(lrt.gene_genes, genecolname, lrt.gene_Simes_p_value, geneid, rank)
    lastexon = sum(lrt.gene_genes.NExons[1:i])
    j = lastexon-lrt.gene_genes.NExons[i]+1:lastexon
    exoncolname = lrt.exoncolname
    marked, cex, exon_id = Int[], Float64[], nothing
    xlab = "Exon"
    if exoncolname !== nothing
        exon_id = string.(lrt.genes[j, exoncolname])
        xlab = "Exon " * exoncolname
        top = topSpliceDGE(lrt; number=Inf, test="exon", FDR)
        m = findall(in(Set(string.(lrt.gene_genes[i:i, genecolname]))), string.(top[!, genecolname]))
        if !isempty(m)
            cex = _fdr_cex(top.FDR[m])
            marked = [findfirst(==(e), exon_id) for e in string.(top[m, exoncolname])]
        end
    end
    return (gene=geneid, exons=collect(j), y=lrt.coefficients[j], exon_id, marked, cex, xlab,
            ylab="logFC (this exon vs the average)", main=geneid)
end

"""
    plotSplice(fit::DiffSplice; geneid=nothing, genecolname=nothing, rank=1, FDR=0.05, xlab="Exon")

The exons of one gene from [`diffSplice`](@ref), as limma's `plotSplice`
draws them: the gene `geneid`, or the one ranked `rank` by the gene-level
F-test. Returns `(gene, exons, y, exon_id, marked, cex, xlab, ylab, main)`
as [`plotSpliceDGE`](@ref) does; the title adds the strand when the gene
annotation has one, and `marked` are the exons whose t-test FDR is below
`FDR`.
"""
function plotSplice(fit::DiffSplice; geneid=nothing, genecolname=nothing, rank::Integer=1, FDR::Real=0.05,
                    xlab::AbstractString="Exon")
    genecolname = genecolname === nothing ? fit.genecolname : String(genecolname)
    i, geneid = _splice_gene(fit.gene_genes, genecolname, fit.gene_F_p_value, geneid, rank)
    j = fit.gene_firstexon[i]:fit.gene_lastexon[i]
    exoncolname = fit.exoncolname
    main = geneid
    strcol = findfirst(c -> occursin("strand", lowercase(c)), names(fit.gene_genes))
    strcol === nothing || (main = geneid * " (" * string(fit.gene_genes[i, strcol]) * ")")
    ylab = "logFC (this " * lowercase(xlab) * " vs rest)"
    exon_id = nothing
    if exoncolname !== nothing
        exon_id = string.(fit.genes[j, exoncolname])
        xlab = xlab * " " * exoncolname
    end
    top = topSplice(fit; test="t", number=Inf, sort_by="none")
    m = findall(in(Set(string.(fit.gene_genes[i:i, genecolname]))), string.(top[!, genecolname]))
    fdr = top.FDR[m]
    sig = fdr .< FDR
    marked, cex = Int[], Float64[]
    if any(sig)
        marked = findall(sig)
        cex = _fdr_cex(fdr[sig])
    end
    return (gene=geneid, exons=collect(j), y=fit.coefficients[j], exon_id, marked, cex, xlab, ylab, main)
end

# ---------------------------------------------------------------------------
# Drawing, with Makie (ext/EdgeRMakieExt.jl): methods are added when a Makie
# backend is loaded (`using CairoMakie`, `using GLMakie`, ...)

"""
    plotMDS!(ax, y; labels=nothing, points=false, kwargs...)

Draw the MDS plot of [`plotMDS`](@ref) (same keywords) into `ax`, a Makie
`Axis` or a figure position such as `fig[1, 1]`, with the library labels
(or points, with `points = true`), axis labels with the variance explained,
as edgeR draws it. `y` can also be an [`MDS`](@ref). Returns the `MDS`.
Needs a Makie backend: `using CairoMakie` (or GLMakie, WGLMakie).
"""
function plotMDS! end

"""
    plotMD!(ax, object; kwargs...)

Draw the mean-difference plot of [`plotMD`](@ref) (same keywords) into
`ax` (a Makie `Axis` or figure position), highlighting `status` as
limma's `plotWithHighlights` does: for test results, up (red) and down
(blue) genes. Returns plotMD's values. Needs a Makie backend.
"""
function plotMD! end

"""
    plotBCV!(ax, y)

Draw edgeR's BCV plot of [`plotBCV`](@ref) into `ax` (a Makie `Axis` or
figure position): tagwise BCVs as points, the common BCV as a line and the
trend as a curve. Needs a Makie backend.
"""
function plotBCV! end

"""
    plotQLDisp!(ax, fit)

Draw edgeR's quasi-likelihood dispersion plot of [`plotQLDisp`](@ref) into
`ax` (a Makie `Axis` or figure position). Needs a Makie backend.
"""
function plotQLDisp! end

"""
    plotSmear!(ax, object; kwargs...)

Draw edgeR's smear (MA) plot of [`plotSmear`](@ref) (same keywords) into
`ax` (a Makie `Axis` or figure position): smeared and outlying genes in
orange, `de_tags` in red, and the lowess curve if `lowess = true`. Needs a
Makie backend.
"""
function plotSmear! end

"""
    plotSpliceDGE!(ax, lrt; kwargs...)
    plotSplice!(ax, fit; kwargs...)

Draw the exons of one gene, as edgeR's `plotSpliceDGE` and limma's
`plotSplice` do ([`plotSpliceDGE`](@ref), [`plotSplice`](@ref), same
keywords), into `ax` (a Makie `Axis` or figure position). Needs a Makie
backend.
"""
function plotSpliceDGE! end

@doc (@doc plotSpliceDGE!) function plotSplice! end
