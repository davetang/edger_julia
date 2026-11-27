# SPDX-License-Identifier: GPL-2.0-or-later
#
# Helpers that reproduce base R behaviour edgeR relies on, plus the Julia
# stand-in for edgeR's CompressedMatrix (R/makeCompressedMatrix.R).
#
# Convention: sums that edgeR does in R code (`sum`, `mean`, `colSums`) use
# `rsum`, because R accumulates them in long double. Sums inside edgeR's C
# code are plain double loops, and the ports keep them as plain loops.

"""
    rsum(x)

Sum with compensated (Neumaier) accumulation. R's `sum`, `mean` and
`colSums` accumulate in long double; a compensated sum is at least as
accurate, so results agree with R to the last bit or so.
"""
function rsum(x)
    s = 0.0
    c = 0.0
    naive = 0.0
    for v in x
        v = Float64(v)
        naive += v
        t = s + v
        c += abs(s) >= abs(v) ? (s - t) + v : (v - t) + s
        s = t
    end
    isfinite(naive) || return naive    # compensation turns Inf into NaN
    return s + c
end

"""R's `mean` for a numeric vector."""
rmean(x) = rsum(x) / length(x)

"""R's `colSums` for a matrix, as a `Vector{Float64}`."""
colsums(x::AbstractMatrix) = [rsum(view(x, :, j)) for j in axes(x, 2)]

"""R's `rowSums` for a matrix, as a `Vector{Float64}`."""
rowsums(x::AbstractMatrix) = [rsum(view(x, i, :)) for i in axes(x, 1)]

# Internal switch, for the tests: false runs every chunked loop serially
const _THREADING = Ref(true)

"""
    foreach_chunk(f, n; grain=16)

Call `f(range)` on consecutive chunks of `1:n`: as tasks spread over Julia's
threads when Julia runs with several (`julia -t auto`), otherwise once with
`1:n`. Gene-wise loops use this where edgeR's C code uses OpenMP. `f` must
only write the entries of shared outputs that belong to its own range and
must allocate its own workspaces; then results do not depend on the number
of threads. The first error raised in a chunk is rethrown as it is, after
every chunk has finished.
"""
function foreach_chunk(f, n::Integer; grain::Integer=16)
    n <= 0 && return nothing
    nt = Threads.nthreads()
    # several chunks per thread, so that slow genes even out
    nchunks = min(4nt, cld(n, grain))
    if nt == 1 || nchunks <= 1 || !_THREADING[]
        f(1:n)
        return nothing
    end
    tasks = [Threads.@spawn f(r) for r in Iterators.partition(1:n, cld(n, nchunks))]
    err = nothing
    for t in tasks
        try
            wait(t)
        catch e
            err === nothing && (err = e isa TaskFailedException ? e.task.exception : e)
        end
    end
    err === nothing || throw(err)
    return nothing
end

"""
    rquantile(x, p)

R's `quantile(x, probs = p)` with the default type 7, for a single
probability and a vector without missing values.
"""
function rquantile(x::AbstractVector{<:Real}, p::Real)
    0 <= p <= 1 || throw(ArgumentError("p must be in [0, 1]"))
    n = length(x)
    n == 0 && return NaN
    xs = sort!(Float64.(x))
    index = 1 + (n - 1) * p
    lo = floor(Int, index)
    hi = ceil(Int, index)
    qs = xs[lo]
    if index > lo && xs[hi] != qs
        h = index - lo
        qs = (1 - h) * qs + h * xs[hi]
    end
    return qs
end

"""R's `median` for a vector without missing values (NaN when empty)."""
function rmedian(x::AbstractVector{<:Real})
    n = length(x)
    n == 0 && return NaN
    xs = sort!(Float64.(x))
    half = (n + 1) ÷ 2
    return isodd(n) ? xs[half] : (xs[half] + xs[half+1]) / 2
end

"""
    rank_average(x)

R's `rank(x)` (ties get the average of their ranks) for finite values.
Comparison uses `<`, so -0.0 and 0.0 tie as they do in R.
"""
function rank_average(x::AbstractVector{<:Real})
    n = length(x)
    p = sortperm(x; lt=<)
    r = Vector{Float64}(undef, n)
    i = 1
    while i <= n
        j = i
        while j < n && x[p[j+1]] == x[p[i]]
            j += 1
        end
        avg = (i + j) / 2
        for k in i:j
            r[p[k]] = avg
        end
        i = j + 1
    end
    return r
end

"""
    hatvalues(x; intercept=true)

R's `stats::hat(x, intercept)`: leverages of the design `x`, with a column of
ones prepended when `intercept` is true. The rank is taken from a pivoted QR
with R's default tolerance of 1e-7.
"""
function hatvalues(x::AbstractMatrix{<:Real}; intercept::Bool=true)
    X = intercept ? hcat(ones(size(x, 1)), x) : Matrix{Float64}(x)
    n = size(X, 1)
    F = qr(X, ColumnNorm())
    d = abs.(diag(F.R))
    r = isempty(d) || d[1] == 0 ? 0 : count(>(1e-7 * d[1]), d)
    Q = F.Q * Matrix{Float64}(I, n, r)
    return vec(sum(abs2, Q; dims=2))
end

"""
    ExpandedMatrix

An `nrow × ncol` read-only view of a scalar (stored 1×1), a per-column row
vector (1×ncol), a per-row column vector (nrow×1) or a full matrix, without
copying. This plays the role of edgeR's CompressedMatrix; build one with
[`expand`](@ref).
"""
struct ExpandedMatrix{A<:AbstractMatrix{Float64}} <: AbstractMatrix{Float64}
    data::A
    nrow::Int
    ncol::Int
end

Base.size(e::ExpandedMatrix) = (e.nrow, e.ncol)
Base.@propagate_inbounds function Base.getindex(e::ExpandedMatrix, i::Int, j::Int)
    @boundscheck checkbounds(e, i, j)
    d = e.data
    return @inbounds d[size(d, 1) == 1 ? 1 : i, size(d, 2) == 1 ? 1 : j]
end

"""True when every row is the same (edgeR's cmx types 2 and 3)."""
rowrepeated(e::ExpandedMatrix) = size(e.data, 1) == 1

"""
    expand(x, nrow, ncol; byrow)

View `x` as an `nrow × ncol` matrix (edgeR's `makeCompressedMatrix`). A
scalar fills everything. A vector holds one value per column when `byrow` is
true (per-sample quantities: library sizes, offsets, weights) and one value
per row otherwise (per-gene quantities: dispersions, prior counts). A matrix
must be `nrow × ncol`, `1 × ncol` or `nrow × 1`.
"""
function expand(x::Real, nrow::Integer, ncol::Integer; byrow::Bool)
    return ExpandedMatrix(fill(Float64(x), 1, 1), Int(nrow), Int(ncol))
end
function expand(x::AbstractVector{<:Real}, nrow::Integer, ncol::Integer; byrow::Bool)
    length(x) == 1 && return expand(only(x), nrow, ncol; byrow)
    v = Vector{Float64}(x)
    if byrow
        length(v) == ncol || throw(DimensionMismatch("expected a vector of length $ncol (one value per column), got $(length(v))"))
        return ExpandedMatrix(reshape(v, 1, ncol), Int(nrow), Int(ncol))
    else
        length(v) == nrow || throw(DimensionMismatch("expected a vector of length $nrow (one value per row), got $(length(v))"))
        return ExpandedMatrix(reshape(v, nrow, 1), Int(nrow), Int(ncol))
    end
end
function expand(x::AbstractMatrix{<:Real}, nrow::Integer, ncol::Integer; byrow::Bool)
    x isa ExpandedMatrix && size(x) == (nrow, ncol) && return x
    m = x isa AbstractMatrix{Float64} ? x : Matrix{Float64}(x)
    sz = size(m)
    sz == (1, 1) || sz == (1, ncol) || sz == (nrow, 1) || sz == (nrow, ncol) ||
        throw(DimensionMismatch("matrix of size $sz cannot be expanded to ($nrow, $ncol)"))
    return ExpandedMatrix(m, Int(nrow), Int(ncol))
end

"""Copy row `i` of `x` into `buf`."""
function getrow!(buf::AbstractVector{Float64}, x::AbstractMatrix, i::Integer)
    @inbounds for j in eachindex(buf)
        buf[j] = x[i, j]
    end
    return buf
end

"""
    check_counts(y) -> Bool

edgeR's `.isAllZero`: error on NaN, negative or infinite counts; return
whether every count is zero.
"""
function check_counts(y::AbstractMatrix{<:Real})
    isempty(y) && return false
    lo, hi = extrema(y)
    (isnan(lo) || isnan(hi)) && throw(ArgumentError("NA counts not allowed"))
    lo < 0 && throw(ArgumentError("Negative counts not allowed"))
    isinf(hi) && throw(ArgumentError("Infinite counts not allowed"))
    return hi == 0
end

# R's ordering: stable, with NaN (R's NA) last in either direction.
_rlt(a, b) = !isnan(a) && (isnan(b) || a < b)
_rgt(a, b) = !isnan(a) && (isnan(b) || a > b)
_req(a, b) = (isnan(a) && isnan(b)) || a == b

"""
    r_order(x; decreasing=false)

R's `order(x)`: a stable sort permutation with NaN last.
"""
function r_order(x::AbstractVector{<:Real}; decreasing::Bool=false)
    lt = decreasing ? _rgt : _rlt
    return sort(collect(eachindex(x)); alg=MergeSort, lt=(i, j) -> lt(x[i], x[j]))
end

"""R's `order(x, y)`: sort by `x`, ties broken by `y`, then by position."""
function r_order(x::AbstractVector{<:Real}, y::AbstractVector{<:Real})
    lt(i, j) = _rlt(x[i], x[j]) || (_req(x[i], x[j]) && _rlt(y[i], y[j]))
    return sort(collect(eachindex(x)); alg=MergeSort, lt=lt)
end

"""
    make_unique(names)

R's `make.unique`: later duplicates get `.1`, `.2`, ..., skipping any
suffixed name already present.
"""
function make_unique(names::AbstractVector{<:AbstractString})
    out = String.(names)
    used = Set(out)
    seen = Set{String}()
    cnt = Dict{String,Int}()
    for i in eachindex(out)
        name = out[i]
        if name in seen
            k = get(cnt, name, 0)
            while true
                k += 1
                candidate = "$name.$k"
                if !(candidate in used)
                    out[i] = candidate
                    push!(used, candidate)
                    break
                end
            end
            cnt[name] = k
        else
            push!(seen, name)
        end
    end
    return out
end

"""
R's `make.names` for a column label (invalid characters become `.`),
followed by this port's `.` to `_` rule.
"""
column_label(s::AbstractString) = replace(replace(s, r"[^A-Za-z0-9._]" => "."), "." => "_")

"""Format a number as R's `as.character` does for contrast labels."""
rnum(x::Real) = isinteger(x) && abs(x) < 1e15 ? string(Int(x)) : string(round(Float64(x); sigdigits=15))
