# Port of edgeR 5.0.0: R/cpm.R, R/rpkm.R, R/addPriorCount.R, R/aveLogCPM.R,
# src/compute_cpm.c and src/add_prior_count.c.
# Original authors: Davis McCarthy, Yunshun Chen, Gordon Smyth (R); Aaron Lun
# (C++); Lizhong Chen (C). cpm.default last modified 18 Aug 2026;
# aveLogCPM C code modified 19 Jul 2026.
#
# The offset/library-size, prior-count, dispersion and weight arguments
# accept a scalar, a vector or a matrix, as in edgeR: see `expand`.
#
# SPDX-License-Identifier: GPL-2.0-or-later

const LN_MILLION = log(1e6)
const LN_TWO = log(2)

"""
    compute_offsets!(prior, offset, priors, offsets, i, log_in, log_out)

edgeR's `compute_offsets` (add_prior_count.c) for gene `i`: scale the prior
counts by each library's size relative to the average library, and add twice
the scaled prior to the library sizes. `offsets` holds library sizes, logged
if `log_in`; the adjusted sizes written to `offset` are logged if `log_out`.
"""
function compute_offsets!(prior::Vector{Float64}, offset::Vector{Float64},
                          priors::AbstractMatrix, offsets::AbstractMatrix, i::Integer,
                          log_in::Bool, log_out::Bool)
    nlib = length(offset)
    for j in 1:nlib
        offset[j] = log_in ? exp(offsets[i, j]) : offsets[i, j]
    end
    ave_lib = 0.0
    for j in 1:nlib
        ave_lib += offset[j]
    end
    ave_lib /= nlib
    for j in 1:nlib
        prior[j] = priors[i, j] * offset[j] / ave_lib
    end
    for j in 1:nlib
        offset[j] += 2 * prior[j]
    end
    if log_out
        for j in 1:nlib
            offset[j] = log(offset[j])
        end
    end
    return nothing
end

# edgeR's .compressPrior / .compressDispersions / .compressWeights /
# .compressOffsets: validate, then view as a genes × samples matrix.
function compress_prior(y::AbstractMatrix, prior_count)
    m = minimum(prior_count)
    isnan(m) && throw(ArgumentError("NA prior counts not allowed"))
    m < 0 && throw(ArgumentError("Negative prior counts not allowed"))
    return expand(prior_count, size(y)...; byrow=false)
end

function compress_dispersions(y::AbstractMatrix, dispersion)
    m = minimum(dispersion)
    isnan(m) && throw(ArgumentError("NA dispersions not allowed"))
    m < 0 && throw(ArgumentError("Negative dispersions not allowed"))
    return expand(dispersion, size(y)...; byrow=false)
end

function compress_weights(y::AbstractMatrix, weights)
    weights === nothing && (weights = 1.0)
    m = minimum(weights)
    isnan(m) && throw(ArgumentError("NA weights not allowed"))
    m <= 0 && throw(ArgumentError("Weights must be positive"))
    return expand(weights, size(y)...; byrow=true)
end

function compress_offsets(y::AbstractMatrix; offset=nothing, lib_size=nothing)
    offset isa ExpandedMatrix && return offset
    if offset === nothing
        lib_size === nothing && (lib_size = colsums(y))
        offset = log.(lib_size)
    end
    isfinite(minimum(offset)) || throw(ArgumentError("offsets must be finite values"))
    return expand(offset, size(y)...; byrow=true)
end

"""
    cpm(y::DGEList; normalized_lib_sizes=true, log=false, prior_count=2)
    cpm(counts; lib_size=nothing, offset=nothing, offset_prior=nothing, log=false, prior_count=2)

Counts per million. Library sizes default to `lib_size .* norm_factors` for a
`DGEList` (just `lib_size` if `normalized_lib_sizes` is false) and to the
column sums for a matrix. An `offset_prior` matrix (`y.offset_prior` for a
`DGEList`) is added to the log library sizes, giving observation-specific
library sizes. An `offset` (log library sizes; a vector per sample or a
matrix) takes precedence over both, as does `y.offset`.

With `log = true`, returns log2-CPM after adding `prior_count` (scaled by
each library's size relative to the average) to every count, and twice that
to the library sizes. `prior_count` is a scalar or one value per gene. Counts
that are still zero give `NaN`.
"""
function cpm(y::DGEList; normalized_lib_sizes::Bool=true, log::Bool=false, prior_count=2)
    y.offset === nothing ||
        return cpm(y.counts; offset=y.offset, log, prior_count)
    lib_size = y.samples.lib_size
    normalized_lib_sizes && (lib_size = lib_size .* y.samples.norm_factors)
    return cpm(y.counts; lib_size, offset_prior=y.offset_prior, log, prior_count)
end

function cpm(y::AbstractMatrix{<:Real}; lib_size=nothing, offset=nothing, offset_prior=nothing, log::Bool=false,
             prior_count=2)
    isempty(y) && return Matrix{Float64}(y)
    ymin = minimum(y)
    isnan(ymin) && throw(ArgumentError("NA counts not allowed"))
    ymin < 0 && throw(ArgumentError("Negative counts not allowed"))
    nr, nc = size(y)

    if offset === nothing
        lib_size === nothing && (lib_size = colsums(y))
        if offset_prior !== nothing
            size(offset_prior) == size(y) || throw(DimensionMismatch("counts and offset_prior must have equal dimensions."))
            lib_size = exp.(Base.log.(collect(lib_size))' .+ offset_prior)
        end
    else
        if offset isa AbstractMatrix
            size(offset) == size(y) || throw(DimensionMismatch("counts and offset must have equal dimensions"))
        else
            length(offset) == nc || throw(DimensionMismatch("if offset is a vector, its length must be the number of samples"))
        end
        lib_size === nothing || @warn "lib_size is ignored in the presence of offset"
        offset_prior === nothing || @warn "offset_prior is ignored in the presence of offset"
        lib_size = exp.(offset)
    end
    minlib = minimum(lib_size)
    isnan(minlib) && throw(ArgumentError("NA library sizes not allowed"))
    minlib <= 0 && throw(ArgumentError("Library sizes should be greater than zero"))
    libs = expand(lib_size, nr, nc; byrow=true)

    out = Matrix{Float64}(y)
    if log
        priors = compress_prior(y, prior_count)
        pptr = Vector{Float64}(undef, nc)
        lptr = Vector{Float64}(undef, nc)
        for i in 1:nr
            compute_offsets!(pptr, lptr, priors, libs, i, false, true)
            for j in 1:nc
                v = out[i, j] + pptr[j]
                out[i, j] = v > 0 ? (Base.log(v) - lptr[j] + LN_MILLION) / LN_TWO : NaN
            end
        end
    else
        for j in 1:nc, i in 1:nr
            out[i, j] = out[i, j] * 1e6 / libs[i, j]
        end
    end
    return out
end

"""
    rpkm(y::DGEList; gene_length=nothing, normalized_lib_sizes=true, log=false, prior_count=2)
    rpkm(counts; gene_length, lib_size=nothing, offset=nothing, offset_prior=nothing, log=false, prior_count=2)

Reads per kilobase per million: [`cpm`](@ref) divided by gene length in kb.
For a `DGEList`, `gene_length` can be a vector, the name of a column of
`y.genes`, or `nothing` to use a column called `Length`, `length` or
`AveLength`, or else the only column whose name contains "length".
"""
function rpkm(y::DGEList; gene_length=nothing, normalized_lib_sizes::Bool=true, log::Bool=false, prior_count=2)
    gene_length = _gene_length(y.genes, gene_length; extra=("AveLength",))
    lib_size = y.samples.lib_size
    if y.offset !== nothing
        loglib = Base.log.(lib_size)
        if minimum(y.offset) > maximum(loglib) || minimum(loglib) > maximum(y.offset)
            @warn "Offset may not reflect library sizes. Scaling offset may be required."
        end
        lib_size = nothing
    elseif normalized_lib_sizes
        lib_size = lib_size .* y.samples.norm_factors
    end
    return rpkm(y.counts; gene_length, lib_size, offset=y.offset, offset_prior=y.offset_prior, log, prior_count)
end

function rpkm(y::AbstractMatrix{<:Real}; gene_length, lib_size=nothing, offset=nothing, offset_prior=nothing,
              log::Bool=false, prior_count=2)
    out = cpm(y; lib_size, offset, offset_prior, log, prior_count)
    length(gene_length) == size(y, 1) || throw(DimensionMismatch("gene_length must have one value per gene"))
    kb = gene_length ./ 1000
    return log ? out .- Base.log2.(kb) : out ./ kb
end

function _gene_length(genes, gene_length; extra=())
    gene_length isa AbstractVector{<:Real} && return gene_length
    genes === nothing && throw(ArgumentError("Gene lengths not found"))
    names = String.(propertynames(genes))
    if gene_length isa Union{AbstractString,Symbol}
        String(gene_length) in names || throw(ArgumentError("gene_length column not found"))
        return genes[!, String(gene_length)]
    end
    for name in ("Length", "length", extra...)
        name in names && return genes[!, name]
    end
    j = findall(n -> occursin("length", lowercase(n)), names)
    length(j) == 1 || throw(ArgumentError("Gene lengths not found"))
    return genes[!, only(j)]
end

"""
    addPriorCount(y; lib_size=nothing, offset=nothing, prior_count=1)

Add library-size-adjusted prior counts to `y`, and twice the adjusted prior to
the library sizes. Returns `(y = adjusted counts, offset = adjusted log
library sizes)`. The offset is one value per sample when `prior_count` is a
scalar and the offsets are per sample, and a genes × samples matrix otherwise.
"""
function addPriorCount(y::AbstractMatrix{<:Real}; lib_size=nothing, offset=nothing, prior_count=1)
    priors = compress_prior(y, prior_count)
    offsets = compress_offsets(y; offset, lib_size)
    nr, nc = size(y)
    yy = Matrix{Float64}(y)
    pptr = Vector{Float64}(undef, nc)
    optr = Vector{Float64}(undef, nc)
    if rowrepeated(offsets) && rowrepeated(priors)
        compute_offsets!(pptr, optr, priors, offsets, 1, true, true)
        for j in 1:nc, i in 1:nr
            yy[i, j] += pptr[j]
        end
        return (y=yy, offset=optr)
    end
    offmat = Matrix{Float64}(undef, nr, nc)
    for i in 1:nr
        compute_offsets!(pptr, optr, priors, offsets, i, true, true)
        for j in 1:nc
            yy[i, j] += pptr[j]
            offmat[i, j] = optr[j]
        end
    end
    return (y=yy, offset=offmat)
end

"""
    aveLogCPM(y::DGEList; normalized_lib_sizes=true, prior_count=2, dispersion=nothing)
    aveLogCPM(counts; lib_size=nothing, offset=nothing, prior_count=2, dispersion=nothing, weights=nothing)

Average log2 counts per million of each gene: the fitted mean of a
negative binomial model with one group, after adding `prior_count`. This is
the abundance measure edgeR uses for every trend.

`dispersion` defaults to `y.common_dispersion`, then 0.05; missing or NaN
values are replaced by the mean of the others. For a `DGEList`, library sizes
are `lib_size .* norm_factors` and `y.weights` are used.
"""
function aveLogCPM(y::DGEList; normalized_lib_sizes::Bool=true, prior_count=2, dispersion=nothing)
    lib_size = y.samples.lib_size
    normalized_lib_sizes && (lib_size = lib_size .* y.samples.norm_factors)
    dispersion === nothing && (dispersion = y.common_dispersion)
    return aveLogCPM(y.counts; lib_size, prior_count, dispersion, weights=y.weights)
end

function aveLogCPM(y::AbstractMatrix{<:Real}; lib_size=nothing, offset=nothing, prior_count=2,
                   dispersion=nothing, weights=nothing)
    nr, nc = size(y)
    nr == 0 && return Float64[]

    # All counts and library sizes zero: equal abundance for every gene.
    if check_counts(y) &&
       (lib_size === nothing || maximum(lib_size) == 0) &&
       (offset === nothing || maximum(offset) == -Inf)
        return fill((-log(nr) + LN_MILLION) / LN_TWO, nr)
    end

    dispersion = _fill_na_dispersion(dispersion)
    disp = compress_dispersions(y, dispersion)
    w = compress_weights(y, weights)
    offsets = compress_offsets(y; offset, lib_size)
    priors = compress_prior(y, prior_count)

    out = Vector{Float64}(undef, nr)
    yptr = Vector{Float64}(undef, nc)
    dptr = similar(yptr)
    wptr = similar(yptr)
    pptr = similar(yptr)
    optr = similar(yptr)
    for i in 1:nr
        getrow!(yptr, y, i)
        getrow!(dptr, disp, i)
        getrow!(wptr, w, i)
        compute_offsets!(pptr, optr, priors, offsets, i, true, true)
        for j in 1:nc
            yptr[j] += pptr[j]
        end
        # edgeR takes maxit and tol from mglmOneGroup's defaults
        beta, _ = glm_one_group(yptr, optr, dptr, wptr, 50, 1e-10, NaN)
        out[i] = (beta + LN_MILLION) / LN_TWO
    end
    return out
end

# aveLogCPM.default: no dispersion means 0.05; NA entries take the mean of the rest.
function _fill_na_dispersion(dispersion)
    dispersion === nothing && return 0.05
    isna(x) = ismissing(x) || isnan(x)
    dispersion isa Real && return isna(dispersion) ? 0.05 : Float64(dispersion)
    na = isna.(dispersion)
    all(na) && return 0.05
    any(na) || return float.(dispersion)
    d = Float64.(coalesce.(dispersion, NaN))
    d[na] .= rmean(d[.!na])
    return d
end
