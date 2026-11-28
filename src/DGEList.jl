# Port of edgeR 5.0.0: R/DGEList.R (DGEList.default), R/subsetting.R
# ("[.DGEList"), R/getOffset.R and R/effectiveLibSizes.R (getNormLibSizes).
# Original authors: Gordon Smyth, Davis McCarthy, Mark Robinson and the edgeR
# team. DGEList.default created 28 Sep 2008, last modified 1 Mar 2023.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    DGEList

Count data with its sample and gene information (edgeR's `DGEList`).

Fields (R component names with `.` replaced by `_`):

- `counts`: genes × samples matrix of non-negative counts
- `samples`: `DataFrame` with one row per sample and columns `group`
  (categorical), `lib_size` and `norm_factors`, followed by any user columns
- `genes`: optional `DataFrame` of gene annotation, one row per gene
- `rownames`, `colnames`: gene and sample identifiers
- `offset`, `weights`: optional genes × samples matrices
- `AveLogCPM`, `common_dispersion`, `trended_dispersion`,
  `tagwise_dispersion`, `trend_method`, `prior_df`, `prior_n`, `span`:
  filled in by later steps of an analysis (for example
  [`estimateDisp`](@ref))
- `pseudo_counts`, `pseudo_lib_size`: counts equalized to a common library
  size, from [`equalizeLibSizes`](@ref) (and [`estimateCommonDisp`](@ref))
- `offset_prior`: a genes × samples matrix of observation-specific
  normalization on the log scale (row means zero), such as from effective
  transcript lengths, independent of the library sizes and added to their
  logs: see [`getOffset`](@ref). Set it with `y.offset_prior = M`.
- `other`: a `Dict` of further components, as edgeR keeps in `y\$other` or at
  the top level of the list (for example from [`catchSalmon`](@ref)).

Functions that "modify" a `DGEList` (for example [`normLibSizes`](@ref))
return a new object. It shares the count matrix with the original, so treat
`counts` as read-only.
"""
mutable struct DGEList{T<:Real}
    counts::Matrix{T}
    samples::DataFrame
    genes::Union{Nothing,DataFrame}
    rownames::Vector{String}
    colnames::Vector{String}
    offset::Union{Nothing,Matrix{Float64}}
    weights::Union{Nothing,Matrix{Float64}}
    AveLogCPM::Union{Nothing,Vector{Float64}}
    common_dispersion::Union{Nothing,Float64}
    trended_dispersion::Union{Nothing,Vector{Float64}}
    tagwise_dispersion::Union{Nothing,Vector{Float64}}
    trend_method::Union{Nothing,String}
    prior_df::Union{Nothing,Float64,Vector{Float64}}
    prior_n::Union{Nothing,Float64,Vector{Float64}}
    span::Union{Nothing,Float64}
    pseudo_counts::Union{Nothing,Matrix{Float64}}
    pseudo_lib_size::Union{Nothing,Float64}
    offset_prior::Union{Nothing,Matrix{Float64}}
    other::Dict{String,Any}
end

"""
    DGEList(counts; lib_size=nothing, norm_factors=nothing, samples=nothing,
            group=nothing, genes=nothing, remove_zeros=false,
            rownames=nothing, colnames=nothing)

Build a [`DGEList`](@ref) from a genes × samples count matrix, as edgeR's
`DGEList()` does for a matrix.

- `lib_size` defaults to the column sums, `norm_factors` to ones.
- `group` defaults to `samples.group` if `samples` has that column, otherwise
  every sample is in group `"1"`. It is stored as a categorical vector:
  levels of a `CategoricalVector` are kept (unused ones dropped), otherwise
  they are sorted.
- `samples` and `genes` are tables (anything a `DataFrame` can be built from)
  with one row per sample and per gene.
- `rownames` default to `"1"`, `"2"`, ... and `colnames` to `"Sample1"`, ...
- `remove_zeros = true` drops genes with no counts in any sample.
"""
function DGEList(counts::AbstractMatrix{T}; lib_size=nothing, norm_factors=nothing,
                 samples=nothing, group=nothing, genes=nothing, remove_zeros::Bool=false,
                 rownames=nothing, colnames=nothing) where {T<:Real}
    isempty(counts) && throw(ArgumentError("'counts' must contain at least one value"))
    lo, hi = extrema(counts)
    (isnan(lo) || isnan(hi)) && throw(ArgumentError("NA counts not allowed"))
    lo < 0 && throw(ArgumentError("Negative counts not allowed"))
    isinf(hi) && throw(ArgumentError("Infinite counts not allowed"))
    ntags, nlib = size(counts)

    rn = rownames === nothing ? string.(1:ntags) : String.(collect(rownames))
    cn = colnames === nothing ? ["Sample$j" for j in 1:nlib] : String.(collect(colnames))
    length(rn) == ntags || throw(DimensionMismatch("length of 'rownames' must equal number of rows in 'counts'"))
    length(cn) == nlib || throw(DimensionMismatch("length of 'colnames' must equal number of columns in 'counts'"))

    # Library sizes
    if lib_size === nothing
        ls = colsums(counts)
        minimum(ls) <= 0 && @warn "At least one library size is zero"
    else
        ls = Float64.(collect(lib_size))
        length(ls) == nlib || throw(DimensionMismatch("length of 'lib_size' must equal number of samples"))
        any(isnan, ls) && throw(ArgumentError("NA library sizes not allowed"))
        m = minimum(ls)
        m < 0 && throw(ArgumentError("negative library sizes not allowed"))
        if m == 0 && any((ls .== 0) .& (colsums(counts) .> 0))
            throw(ArgumentError("library size set to zero but counts for that sample are nonzero"))
        end
    end

    # Normalization factors
    if norm_factors === nothing
        nf = ones(nlib)
    else
        nf = Float64.(collect(norm_factors))
        length(nf) == nlib || throw(DimensionMismatch("Length of 'norm_factors' must equal number of columns in 'counts'"))
        any(isnan, nf) && throw(ArgumentError("NA norm factors not allowed"))
        minimum(nf) <= 0 && throw(ArgumentError("norm factors must be positive"))
        abs(sum(log.(nf))) > 1e-6 && @warn "norm factors don't multiply to 1"
    end

    # Sample information, taking group from it if not given
    extra = nothing
    if samples !== nothing
        extra = DataFrame(samples; copycols=true)
        nrow(extra) == nlib || throw(DimensionMismatch("Number of rows in 'samples' must equal number of columns in 'counts'"))
        if hasproperty(extra, :group)
            group === nothing && (group = extra.group)
            select!(extra, Not(:group))
        end
    end
    g = if group === nothing
        categorical(fill("1", nlib))
    else
        length(group) == nlib || throw(DimensionMismatch("Length of 'group' must equal number of columns in 'counts'"))
        droplevels!(categorical(collect(group)))
    end
    sam = DataFrame(group=g, lib_size=ls, norm_factors=nf)
    extra === nothing || (sam = hcat(sam, extra; makeunique=true))

    # Gene annotation
    gen = nothing
    if genes !== nothing
        gen = DataFrame(genes; copycols=true)
        nrow(gen) == ntags || throw(DimensionMismatch("Counts and genes have different numbers of rows"))
        allunique(rn) || @warn "Count matrix has duplicated rownames"
    end

    y = DGEList{T}(Matrix{T}(counts), sam, gen, rn, cn,
                   nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing, nothing,
                   nothing, nothing, nothing, Dict{String,Any}())

    if remove_zeros
        allzero = [all(iszero, view(counts, i, :)) for i in 1:ntags]
        if any(allzero)
            y = y[.!allzero, :]
            @info "Removing $(count(allzero)) rows with all zero counts"
        end
    end
    return y
end

Base.size(y::DGEList) = size(y.counts)
Base.size(y::DGEList, d::Integer) = size(y.counts, d)

function Base.copy(y::DGEList{T}) where {T}
    return DGEList{T}(y.counts, copy(y.samples), y.genes === nothing ? nothing : copy(y.genes),
                      y.rownames, y.colnames, y.offset, y.weights, y.AveLogCPM,
                      y.common_dispersion, y.trended_dispersion, y.tagwise_dispersion,
                      y.trend_method, y.prior_df, y.prior_n, y.span, y.pseudo_counts, y.pseudo_lib_size,
                      y.offset_prior, copy(y.other))
end

Base.show(io::IO, y::DGEList) = print(io, "DGEList(", size(y, 1), " genes × ", size(y, 2), " samples)")

function Base.show(io::IO, ::MIME"text/plain", y::DGEList)
    ng, ns = size(y)
    println(io, "DGEList with ", ng, " genes and ", ns, " samples")
    show(io, MIME("text/plain"), hcat(DataFrame(sample=y.colnames), y.samples);
         summary=false, eltypes=false, show_row_number=false)
    extras = [name for name in (:genes, :offset, :weights, :AveLogCPM, :common_dispersion,
                                :trended_dispersion, :tagwise_dispersion, :prior_df, :pseudo_counts, :offset_prior)
              if getfield(y, name) !== nothing]
    isempty(y.other) || push!(extras, Symbol("other: " * join(sort(collect(keys(y.other))), ", ")))
    isempty(extras) || print(io, "\nalso: ", join(extras, ", "))
end

# Subscripts: Colon, integers, Bools, or names.
_subscript(i::Colon, n, names) = i
_subscript(i::Integer, n, names) = [Int(i)]
function _subscript(i::AbstractVector{Bool}, n, names)
    length(i) == n || throw(BoundsError(names, i))
    return findall(i)
end
_subscript(i::AbstractVector{<:Integer}, n, names) = collect(Int, i)
_subscript(i::AbstractString, n, names) = _subscript([i], n, names)
function _subscript(i::AbstractVector{<:AbstractString}, n, names)
    pos = Dict(name => k for (k, name) in Iterators.reverse(collect(enumerate(names))))
    return [get(() -> throw(KeyError(s)), pos, s) for s in i]
end

_take(x::Nothing, i) = nothing
_take(x::Real, i) = x
_take(x::AbstractVector, i) = x[i]
_take(x::AbstractMatrix, i, j) = x[i, j]
_take(x::Nothing, i, j) = nothing

"""
    getindex(y::DGEList, i, j; keep_lib_sizes=true)

Subset genes `i` and samples `j` (`y[i, j]`, as edgeR's `[.DGEList`). Both
subscripts are required; use `:` for all. Subscripts can be integers,
`Bool` vectors or names. Library sizes are kept unless `keep_lib_sizes` is
false, in which case they are recomputed from the remaining genes. Unused
group levels are dropped when samples are subset.

Julia's `y[i, j]` syntax cannot take keywords, so write
`getindex(y, i, j; keep_lib_sizes=false)` for R's
`y[i, j, keep.lib.sizes=FALSE]`.
"""
function Base.getindex(y::DGEList{T}, i, j; keep_lib_sizes::Bool=true) where {T}
    ri = _subscript(i, size(y, 1), y.rownames)
    cj = _subscript(j, size(y, 2), y.colnames)
    counts = y.counts[ri, cj]
    samples = y.samples[cj, :]
    (ri isa Colon || keep_lib_sizes) || (samples.lib_size = colsums(counts))
    cj isa Colon || droplevels!(samples.group)
    genes = y.genes === nothing ? nothing : y.genes[ri, :]
    return DGEList{T}(counts, samples, genes, y.rownames[ri], y.colnames[cj],
                      _take(y.offset, ri, cj), _take(y.weights, ri, cj),
                      _take(y.AveLogCPM, ri), y.common_dispersion,
                      _take(y.trended_dispersion, ri), _take(y.tagwise_dispersion, ri),
                      y.trend_method, _take(y.prior_df, ri), _take(y.prior_n, ri), y.span,
                      _take(y.pseudo_counts, ri, cj), y.pseudo_lib_size, _take(y.offset_prior, ri, cj),
                      copy(y.other))
end

"""
    getOffset(y::DGEList)

The offset used in model fitting (edgeR's `getOffset`): `y.offset` if set,
otherwise `log.(lib_size .* norm_factors)`, one value per sample, plus
`y.offset_prior` if set (then a genes × samples matrix).
"""
function getOffset(y::DGEList)
    y.offset === nothing || return y.offset
    loglib = log.(y.samples.lib_size .* y.samples.norm_factors)
    y.offset_prior === nothing && return loglib
    return y.offset_prior .+ loglib'
end

"""
    getNormLibSizes(y; log=false)

Effective (normalized) library sizes: `lib_size .* norm_factors` for a
[`DGEList`](@ref) (or `exp` of its offset's first row when it has an offset),
and the column sums for a count matrix. With `log = true`, natural logs.
"""
function getNormLibSizes(y::DGEList; log::Bool=false)
    if y.offset !== nothing
        els = y.offset[1, :]
        return log ? els : exp.(els)
    end
    els = y.samples.lib_size .* y.samples.norm_factors
    return log ? Base.log.(els) : els
end

function getNormLibSizes(y::AbstractMatrix{<:Real}; log::Bool=false)
    els = colsums(y)
    return log ? Base.log.(els) : els
end
