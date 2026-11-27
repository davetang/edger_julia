# SPDX-License-Identifier: GPL-2.0-or-later

"""
    RefTools

Read the reference outputs written by `test/reference/make_refs.R` (format in
`test/reference/helpers.R`) and compare Julia results against them.
"""
module RefTools

using TOML

export ref, has_ref, ref_manifest, close_to_ref, check_table, RTOL_EXACT, RTOL_ITER

const REF_DIR = joinpath(@__DIR__, "reference", "data")

"""Tolerance for closed-form results (cpm, TMM factors, ...)."""
const RTOL_EXACT = 1e-12
"""Tolerance for iterative results (GLM fits, dispersion estimates, ...)."""
const RTOL_ITER = 1e-8

"""Whether `test/reference/data/<case>/<name>.tsv` exists."""
has_ref(case::AbstractString, name::AbstractString) = isfile(joinpath(REF_DIR, case, name * ".tsv"))

"""Versions the references were generated with (`data/manifest.toml`)."""
ref_manifest() = TOML.parsefile(joinpath(REF_DIR, "manifest.toml"))

function parse_cell(::Type{Float64}, s)
    s == "NA" && return missing
    v = tryparse(Float64, s)
    v === nothing && error("not a double: $(repr(s))")
    return v
end
function parse_cell(::Type{Int}, s)
    s == "NA" && return missing
    v = tryparse(Int, s)
    v === nothing && error("not an integer: $(repr(s))")
    return v
end
function parse_cell(::Type{Bool}, s)
    s == "TRUE" && return true
    s == "FALSE" && return false
    s == "NA" && return missing
    error("not a logical: $(repr(s))")
end
parse_cell(::Type{String}, s) = s == "NA" ? missing : String(s)

const R_TYPES = Dict("double" => Float64, "integer" => Int,
                     "logical" => Bool, "character" => String)

rtype(name) = get(() -> error("unknown reference type $(repr(name))"), R_TYPES, name)

# Element type T when nothing is missing, Union{Missing,T} otherwise.
function parse_cells(T, cells)
    vals = [parse_cell(T, c) for c in cells]
    any(ismissing, vals) ? convert(Array{Union{Missing,T}}, vals) : convert(Array{T}, vals)
end

"""
    ref(case, name)

Read `test/reference/data/<case>/<name>.tsv`. Returns a `Vector`, a `Matrix`,
or (for an R data frame) a `NamedTuple` of column vectors, with `.` in column
names replaced by `_` as in the port (`lib.size` becomes `lib_size`). R's NA
becomes `missing` (and widens the element type); NaN stays `NaN`.
"""
function ref(case::AbstractString, name::AbstractString)
    path = joinpath(REF_DIR, case, name * ".tsv")
    lines = readlines(path)
    isempty(lines) || startswith(lines[1], "# ") || error("$path: missing header line")
    meta = Dict(String(k) => String(v) for (k, v) in
                (split(kv, '='; limit=2) for kv in split(lines[1][3:end])))
    body = lines[2:end]
    kind = meta["kind"]
    if kind == "vector"
        n = parse(Int, meta["length"])
        length(body) == n || error("$path: expected $n values, found $(length(body))")
        return parse_cells(rtype(meta["type"]), body)
    elseif kind == "matrix"
        nr, nc = parse.(Int, split(meta["dim"], ','))
        length(body) == nr || error("$path: expected $nr rows, found $(length(body))")
        T = rtype(meta["type"])
        nc == 0 && return Matrix{T}(undef, nr, 0)     # R writes an empty line per row
        cells = Matrix{SubString{String}}(undef, nr, nc)
        for (i, line) in enumerate(body)
            row = split(line, '\t')
            length(row) == nc || error("$path: row $i has $(length(row)) fields, expected $nc")
            cells[i, :] = row
        end
        return parse_cells(T, cells)
    elseif kind == "table"
        types = rtype.(split(meta["types"], ','))
        nr = parse(Int, meta["nrow"])
        # R's `lib.size` becomes `lib_size`, the port's naming rule
        names = Symbol.(replace.(split(body[1], '\t'), '.' => '_'))
        rows = [split(line, '\t') for line in body[2:end]]
        length(rows) == nr || error("$path: expected $nr rows, found $(length(rows))")
        all(r -> length(r) == length(names), rows) || error("$path: ragged table")
        cols = [parse_cells(types[j], [r[j] for r in rows]) for j in eachindex(names)]
        return NamedTuple{Tuple(names)}(Tuple(cols))
    else
        error("$path: unknown kind $(repr(kind))")
    end
end

# Element-wise agreement: missing matches missing, NaN matches NaN, equal
# values (including infinities) match, otherwise |a - e| <= atol + rtol*max(|a|, |e|).
function cell_close(a, e, rtol, atol)
    (ismissing(a) || ismissing(e)) && return ismissing(a) && ismissing(e)
    (a isa Number && e isa Number) || return isequal(a, e)
    (isnan(a) || isnan(e)) && return isnan(a) && isnan(e)
    a == e && return true
    (isinf(a) || isinf(e)) && return false
    return abs(a - e) <= atol + rtol * max(abs(a), abs(e))
end

function relerr(a::Number, e::Number)
    a == e && return 0.0
    r = abs(a - e) / max(abs(a), abs(e))
    return isnan(r) ? Inf : r    # NaN against a number, or Inf against -Inf
end
relerr(a, e) = isequal(a, e) ? 0.0 : Inf

"""
    close_to_ref(actual, expected; rtol=RTOL_EXACT, atol=0.0) -> Bool

True when `actual` and `expected` have the same shape and agree element by
element (see `cell_close`). On failure, prints how many elements disagree and
the worst one, so `@test close_to_ref(x, ref(...))` explains itself. With
`na_as_nan`, R's NA in `expected` matches NaN, for places where the port
returns NaN for R's NA.
"""
function close_to_ref(actual, expected; rtol::Real=RTOL_EXACT, atol::Real=0.0, na_as_nan::Bool=false)
    actual isa Number && (actual = [actual])
    expected isa Number && (expected = [expected])
    na_as_nan && (expected = map(x -> ismissing(x) ? NaN : x, expected))
    if size(actual) != size(expected)
        @info "close_to_ref: size $(size(actual)) differs from reference $(size(expected))"
        return false
    end
    ok = [cell_close(a, e, rtol, atol) for (a, e) in zip(actual, expected)]
    all(ok) && return true
    bad = findall(!, ok)
    worst = bad[argmax([relerr(actual[i], expected[i]) for i in bad])]
    idx = Tuple(CartesianIndices(actual)[worst])
    @info "close_to_ref: $(length(bad)) of $(length(ok)) elements differ" index=idx actual=actual[worst] expected=expected[worst] relerr=relerr(actual[worst], expected[worst]) rtol atol
    return false
end

"""
    check_table(actual::DataFrame, expected::NamedTuple; cols=(;), kwargs...) -> Bool

Same column names in the same order, and every column close (numbers) or
equal (everything else), using `close_to_ref` with `kwargs`. `cols` maps
column names to tolerances that override `kwargs` for that column, e.g.
`cols=(F=(atol=1e-8,),)`.
"""
function check_table(actual, expected::NamedTuple; cols=(;), kwargs...)
    an = collect(String.(propertynames(actual)))
    en = collect(String.(keys(expected)))
    if an != en
        @info "check_table: columns differ" actual=an expected=en
        return false
    end
    ok = true
    for name in en
        a = getproperty(actual, Symbol(name))
        e = expected[Symbol(name)]
        kw = haskey(cols, Symbol(name)) ? merge(NamedTuple(kwargs), cols[Symbol(name)]) : kwargs
        good = close_to_ref(a, e; kw...)
        good || @info "check_table: column $name differs"
        ok &= good
    end
    return ok
end

end # module RefTools
