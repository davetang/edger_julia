# Port of edgeR 5.0.0: R/filterByExpr.R.
# Original author: Gordon Smyth. Created 13 Nov 2017; presets and
# max.n.samples added 9 Oct 2026; last modified 18 Oct 2026.
#
# SPDX-License-Identifier: GPL-2.0-or-later

const FILTER_PRESETS = Dict(
    # The historical defaults (2020 onwards)
    "stringent" => (min_count=10, min_total_count=15, large_n=10, min_prop=0.7, max_n_samples=40),
    "moderate" => (min_count=6, min_total_count=10, large_n=4, min_prop=0.5, max_n_samples=20),
    # Minimal filtering, for methods robust to small counts (glmQLFit, voomLmFit)
    "lenient" => (min_count=1, min_total_count=6, large_n=2, min_prop=0.5, max_n_samples=10),
)

"""
    filterByExpr(y::DGEList; design=nothing, group=nothing, lib_size=nothing, kwargs...)
    filterByExpr(counts; design=nothing, group=nothing, min_sample_size=nothing,
                 lib_size=nothing, min_count=10, min_total_count=15, large_n=10,
                 min_prop=0.7, max_n_samples=40, preset=nothing)

Which genes have enough counts to keep for a differential expression
analysis: a `BitVector`, one entry per gene.

A gene is kept if it has at least `min_total_count` counts in total and a
count-per-million of at least `min_count / median(lib_size) * 1e6` in at least
`n` samples. `n` is the smallest group size (from `group`, or `1/max(hat
values)` of `design`), or `min_sample_size`; above `large_n` only `min_prop`
of the extra samples are needed, and `n` is capped at `max_n_samples`.

`preset` (`"stringent"`, `"moderate"` or `"lenient"`) sets all five
thresholds together; `"stringent"` matches the defaults. For a `DGEList`,
`group` defaults to `samples.group` and `lib_size` to the normalized library
sizes.
"""
function filterByExpr(y::DGEList; design=nothing, group=nothing, lib_size=nothing, kwargs...)
    if design === nothing && group === nothing
        group = y.samples.group
        length(levels(group)) == 1 && @info "Treating all samples as belonging to one group."
    end
    lib_size === nothing && (lib_size = y.samples.lib_size .* y.samples.norm_factors)
    return filterByExpr(y.counts; design, group, lib_size, kwargs...)
end

function filterByExpr(y::AbstractMatrix{<:Real}; design=nothing, group=nothing, min_sample_size=nothing,
                      lib_size=nothing, min_count=nothing, min_total_count=nothing, large_n=nothing,
                      min_prop=nothing, max_n_samples=nothing, preset=nothing)
    lib_size === nothing && (lib_size = colsums(y))

    individual = (; min_count, min_total_count, large_n, min_prop, max_n_samples)
    if preset === nothing
        s = map(something, individual, FILTER_PRESETS["stringent"])
    else
        haskey(FILTER_PRESETS, String(preset)) ||
            throw(ArgumentError("preset must be one of \"stringent\", \"moderate\" or \"lenient\""))
        any(!isnothing, individual) && @info "Using $preset settings. Ignoring arguments set individually."
        s = FILTER_PRESETS[String(preset)]
    end

    # Minimum effective sample size for any of the coefficients
    mss = if min_sample_size !== nothing
        min_sample_size
    elseif group !== nothing
        minimum(count(==(g), group) for g in unique(group))
    elseif design !== nothing
        1 / maximum(hatvalues(_design(design)[1]))
    else
        @info "No group or design set. Assuming all samples belong to one group."
        size(y, 2)
    end

    # For the first few samples require expression in every one; beyond
    # large_n, in just a proportion of the extra samples
    mss > s.large_n && (mss = s.large_n + (mss - s.large_n) * s.min_prop)

    # When all the groups are large, any gene expressed in max_n_samples
    mss = min(mss, s.max_n_samples)

    # CPM cutoff
    cpm_cutoff = s.min_count / rmedian(lib_size) * 1e6
    CPM = cpm(y; lib_size)
    tol = 1e-14
    keep_cpm = [count(>=(cpm_cutoff), view(CPM, i, :)) >= mss - tol for i in axes(y, 1)]

    # Total count cutoff
    keep_total = rowsums(y) .>= s.min_total_count - tol

    return keep_cpm .& keep_total
end
