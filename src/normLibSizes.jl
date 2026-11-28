# Port of edgeR 5.0.0: R/normLibSizes.R and the helpers in
# R/calcNormFactors.R (.calcFactorTMM, .calcFactorTMMwsp, .calcFactorRLE,
# .calcFactorQuantile).
# Original authors: Mark Robinson, Gordon Smyth and the edgeR team.
# normLibSizes.default created 22 Oct 2009, last modified 1 Nov 2026;
# TMMwsp by Gordon Smyth, created 19 Sep 2018, last modified 9 Jun 2020.
#
# SPDX-License-Identifier: GPL-2.0-or-later

const NORM_METHODS = ("TMM", "TMMwsp", "RLE", "upperquartile", "none")

"""
    normLibSizes(y::DGEList; method="TMM", refColumn=nothing, logratioTrim=0.3,
                 sumTrim=0.05, doWeighting=true, Acutoff=-1e10, p=0.75, renormalize_offset=false)
    normLibSizes(counts; lib_size=nothing, offset_prior=nothing, <same keywords>)

Normalization factors that scale the library sizes so that most genes are
not differentially expressed between samples. For a `DGEList`, returns a copy
with `samples.norm_factors` set. If it has an offset matrix, `y` is returned
unchanged (with a message), unless `renormalize_offset = true`: then the
offset is turned into an `offset_prior` relative to the library sizes and
the library sizes are normalized. For a count matrix, returns the factors,
which multiply to one.

An `offset_prior` (`y.offset_prior`), observation-specific normalization
such as from transcript lengths, is combined with the library sizes by TMM;
the other methods ignore it.

Methods:
- `"TMM"`: trimmed mean of M-values against a reference sample (the one
  whose upper quartile is closest to the mean, or `refColumn`), trimming
  `logratioTrim` of the log-ratios and `sumTrim` of the average log
  expression at each end, weighted by inverse asymptotic variance if
  `doWeighting`; genes with average log expression ≤ `Acutoff` are ignored.
- `"TMMwsp"`: TMM with singleton pairing, for data with many zeros.
- `"RLE"`: relative log expression (median ratio to the geometric mean).
- `"upperquartile"`: scale by the `p` quantile of each sample.
- `"none"`: all factors one.
"""
function normLibSizes(object::DGEList; renormalize_offset::Bool=false, kwargs...)
    out = copy(object)
    if object.offset !== nothing
        object.offset_prior === nothing ||
            throw(ArgumentError("Object contains both offset and offset_prior matrices."))
        if !renormalize_offset
            @info "Data object contains offset matrix so skipping library size normalization"
            return object
        end
        @info "Converting offset matrix to offset_prior with normalized library sizes"
        out.offset_prior = Matrix{Float64}(expand(object.offset, size(object)...; byrow=true)) .-
                           log.(object.samples.lib_size)'
        # edgeR keeps the offset too, which then takes precedence (getOffset)
        # and hides the new normalization: drop it
        out.offset = nothing
    end
    out.samples.norm_factors = normLibSizes(object.counts; lib_size=object.samples.lib_size,
                                            offset_prior=out.offset_prior, kwargs...)
    return out
end

function normLibSizes(object::AbstractMatrix{<:Real}; lib_size=nothing, offset_prior=nothing, method="TMM",
                      refColumn=nothing, logratioTrim::Real=0.3, sumTrim::Real=0.05,
                      doWeighting::Bool=true, Acutoff::Real=-1e10, p::Real=0.75)
    x = object
    if !isempty(x)
        minx = minimum(x)
        isnan(minx) && throw(ArgumentError("NA counts not allowed"))
        minx < 0 && throw(ArgumentError("Negative counts not allowed"))
    end
    nsamples = size(x, 2)

    if lib_size === nothing
        lib_size = colsums(x)
    else
        ls = Float64.(lib_size isa Real ? [lib_size] : collect(lib_size))
        any(isnan, ls) && throw(ArgumentError("NA lib_size not permitted"))
        if length(ls) != nsamples
            length(ls) > 1 && @warn "normLibSizes: length(lib_size) doesn't match number of samples"
            ls = ls[mod1.(1:nsamples, length(ls))]
        end
        lib_size = ls
    end

    method = String(method)
    if method == "TMMwzp"
        method = "TMMwsp"
        @info "TMMwzp has been renamed to TMMwsp"
    end
    method in NORM_METHODS || throw(ArgumentError("method must be one of $(join(NORM_METHODS, ", "))"))

    # Combine offset_prior with the library sizes: one per observation
    lsm = nothing
    if offset_prior !== nothing
        size(offset_prior) == size(x) ||
            throw(ArgumentError("data object and offset_prior are not of same dimensions"))
        lsm = exp.(offset_prior .+ log.(lib_size)')
        method == "TMM" || @info "ignoring offset_prior for $method method"
    end

    # Remove genes with no counts (from lsm too, which edgeR does not do)
    nonzero = [any(>(0), view(x, i, :)) for i in axes(x, 1)]
    if !all(nonzero)
        x = x[nonzero, :]
        lsm === nothing || (lsm = lsm[nonzero, :])
    end

    # Degenerate cases
    (size(x, 1) == 0 || nsamples == 1) && (method = "none")

    f = if method == "TMM"
        if refColumn === nothing
            f75 = lsm === nothing ? [rquantile(view(x, :, i), 0.75) / lib_size[i] for i in 1:nsamples] :
                  [rquantile(view(x, :, i) ./ view(lsm, :, i), 0.75) for i in 1:nsamples]
            refColumn = rmedian(f75) < 1e-20 ? argmax(colsums(sqrt.(x))) :
                        argmin(abs.(f75 .- rmean(f75)))
        end
        ref = view(x, :, refColumn)
        if lsm === nothing
            [calc_factor_tmm(view(x, :, i), ref, lib_size[i], lib_size[refColumn];
                             logratioTrim, sumTrim, doWeighting, Acutoff) for i in 1:nsamples]
        else
            [calc_factor_tmm(view(x, :, i), ref, view(lsm, :, i), view(lsm, :, refColumn);
                             logratioTrim, sumTrim, doWeighting, Acutoff) for i in 1:nsamples]
        end
    elseif method == "TMMwsp"
        refColumn === nothing && (refColumn = argmax(colsums(sqrt.(x))))
        ref = view(x, :, refColumn)
        [calc_factor_tmmwsp(view(x, :, i), ref, lib_size[i], lib_size[refColumn];
                            logratioTrim, sumTrim, doWeighting) for i in 1:nsamples]
    elseif method == "RLE"
        calc_factor_rle(x) ./ lib_size
    elseif method == "upperquartile"
        calc_factor_quantile(x, lib_size, p)
    else
        ones(nsamples)
    end

    # Factors should multiply to one
    return f ./ exp(rmean(log.(f)))
end

"""
    calcNormFactors(object; kwargs...)

The old name of [`normLibSizes`](@ref), kept for compatibility. For a
`DGEList` with an offset matrix it warns and still recomputes the factors,
as edgeR's `calcNormFactors` does.
"""
function calcNormFactors(object::DGEList; kwargs...)
    Base.depwarn("calcNormFactors is deprecated: it has been renamed to normLibSizes", :calcNormFactors)
    object.offset === nothing ||
        @warn "object contains offsets, which take precedence over library sizes and norm factors (and which will not be recomputed)."
    out = copy(object)
    out.samples.norm_factors = normLibSizes(object.counts; lib_size=object.samples.lib_size, kwargs...)
    return out
end

function calcNormFactors(object::AbstractMatrix{<:Real}; kwargs...)
    Base.depwarn("calcNormFactors is deprecated: it has been renamed to normLibSizes", :calcNormFactors)
    return normLibSizes(object; kwargs...)
end

# R's sum(x, na.rm = TRUE), which drops NaN as well as NA.
sum_narm(x) = rsum(v for v in x if !isnan(v))

"""TMM factor between an observed and a reference library (.calcFactorTMM)."""
function calc_factor_tmm(obs, ref, nO, nR; logratioTrim::Real=0.3, sumTrim::Real=0.05,
                         doWeighting::Bool=true, Acutoff::Real=-1e10)
    obs = Float64.(obs)
    ref = Float64.(ref)
    logR = log2.((obs ./ nO) ./ (ref ./ nR))            # log ratio of expression
    absE = (log2.(obs ./ nO) .+ log2.(ref ./ nR)) ./ 2  # absolute expression
    v = (nO .- obs) ./ nO ./ obs .+ (nR .- ref) ./ nR ./ ref  # asymptotic variance

    # Remove infinite values, cutoff based on A
    fin = isfinite.(logR) .& isfinite.(absE) .& (absE .> Acutoff)
    logR = logR[fin]
    absE = absE[fin]
    v = v[fin]

    (isempty(logR) || maximum(abs, logR) < 1e-6) && return 1.0

    n = length(logR)
    loL = floor(n * logratioTrim) + 1
    hiL = n + 1 - loL
    loS = floor(n * sumTrim) + 1
    hiS = n + 1 - loS

    # Ranks rather than order statistics, so ties are handled as in R
    rL = rank_average(logR)
    rS = rank_average(absE)
    keep = (rL .>= loL) .& (rL .<= hiL) .& (rS .>= loS) .& (rS .<= hiS)

    f = if doWeighting
        sum_narm(logR[keep] ./ v[keep]) / sum_narm(1 ./ v[keep])
    else
        k = filter(!isnan, logR[keep])
        rsum(k) / length(k)
    end

    # Missing if the two libraries share no features with positive counts
    isnan(f) && (f = 0.0)
    return 2^f
end

"""TMM with pairing of singleton positive counts (.calcFactorTMMwsp)."""
function calc_factor_tmmwsp(obs, ref, libsize_obs::Real, libsize_ref::Real; logratioTrim::Real=0.3,
                            sumTrim::Real=0.05, doWeighting::Bool=true)
    obs = Float64.(obs)
    ref = Float64.(ref)
    eps = 1e-14    # floating-point zero

    # Identify zero counts and remove double zeros
    npos = 2 .* (obs .> eps) .+ (ref .> eps)
    both = npos .!= 0
    obs = obs[both]
    ref = ref[both]
    npos = npos[both]

    # Pair up as many singleton positives as possible; the unpaired ones are
    # discarded so that no zeros remain
    zero_obs = npos .== 1
    zero_ref = npos .== 2
    k = zero_obs .| zero_ref
    n_eligible = min(count(zero_obs), count(zero_ref))
    if n_eligible > 0
        refk = sort(ref[k]; rev=true)[1:n_eligible]
        obsk = sort(obs[k]; rev=true)[1:n_eligible]
        obs = vcat(obs[.!k], obsk)
        ref = vcat(ref[.!k], refk)
    else
        obs = obs[.!k]
        ref = ref[.!k]
    end

    n = length(obs)
    n == 0 && return 1.0

    # M and A values
    obs_p = obs ./ libsize_obs
    ref_p = ref ./ libsize_ref
    M = log2.(obs_p ./ ref_p)
    A = 0.5 .* log2.(obs_p .* ref_p)
    maximum(abs, M) < 1e-6 && return 1.0

    # M order, breaking ties by shrunk M; sortperm is stable like R's order
    obs_p_shrunk = (obs .+ 0.5) ./ (libsize_obs + 0.5)
    ref_p_shrunk = (ref .+ 0.5) ./ (libsize_ref + 0.5)
    M_shrunk = log2.(obs_p_shrunk ./ ref_p_shrunk)
    o_M = sortperm(collect(zip(M, M_shrunk)); lt=(a, b) -> a[1] < b[1] || (a[1] == b[1] && a[2] < b[2]))
    o_A = sortperm(A; lt=<)

    # Trim. R's lo:hi counts down when lo > hi, so mirror that.
    rseq(lo, hi) = lo <= hi ? (lo:hi) : (lo:-1:hi)
    loM = trunc(Int, n * logratioTrim) + 1
    hiM = n + 1 - loM
    keep_M = falses(n)
    keep_M[o_M[rseq(loM, hiM)]] .= true
    loA = trunc(Int, n * sumTrim) + 1
    hiA = n + 1 - loA
    keep_A = falses(n)
    keep_A[o_A[rseq(loA, hiA)]] .= true
    keep = keep_M .& keep_A
    M = M[keep]

    TMM = if doWeighting
        obs_p = obs_p[keep]
        ref_p = ref_p[keep]
        v = (1 .- obs_p) ./ obs_p ./ libsize_obs .+ (1 .- ref_p) ./ ref_p ./ libsize_ref
        w = (1 + 1e-6) ./ (v .+ 1e-6)
        rsum(w .* M) / rsum(w)
    else
        rmean(M)
    end
    return 2^TMM
end

"""Scale factors as in Anders and Huber (2010) (.calcFactorRLE)."""
function calc_factor_rle(x::AbstractMatrix)
    gm = [exp(rmean(log.(view(x, i, :)))) for i in axes(x, 1)]
    pos = gm .> 0
    return [rmedian(view(x, pos, j) ./ gm[pos]) for j in axes(x, 2)]
end

"""Generalized upper-quartile normalization (.calcFactorQuantile)."""
function calc_factor_quantile(x::AbstractMatrix, lib_size, p::Real)
    f = [rquantile(view(x, :, j), p) for j in axes(x, 2)]
    minimum(f) == 0 && @warn "One or more quantiles are zero"
    return f ./ lib_size
end
