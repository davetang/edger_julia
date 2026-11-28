# SPDX-License-Identifier: GPL-2.0-or-later
#
# Transcript quantifications with overdispersion from resampling: edgeR's
# catchSalmon (R/catchSalmon.R, with .imputeEffectiveLengths) and catchRSEM
# (R/catchRSEM.R), and splitGencodeTxNames. Original authors: Gordon Smyth
# and Pedro Baldoni; catchSalmon last modified 21 Oct 2026, catchRSEM 21 Oct
# 2026.
#
# edgeR reads Salmon's JSON with jsonlite and its tables with readr. Here a
# small JSON reader and zlib (Zlib_jll, part of Julia) do the same.

# ---------------------------------------------------------------------------
# JSON, enough for Salmon's meta_info.json: objects, arrays, strings,
# numbers, true, false, null

function _parse_json(s::AbstractString)
    s = String(s)
    i = Ref(firstindex(s))
    v = _json_value(s, i)
    _json_space(s, i)
    i[] <= lastindex(s) && throw(ArgumentError("invalid JSON: trailing text"))
    return v
end

function _json_space(s, i)
    while i[] <= lastindex(s) && isspace(s[i[]])
        i[] = nextind(s, i[])
    end
end

function _json_value(s, i)
    _json_space(s, i)
    i[] > lastindex(s) && throw(ArgumentError("invalid JSON: unexpected end"))
    c = s[i[]]
    if c == '{'
        d = Dict{String,Any}()
        i[] = nextind(s, i[])
        _json_space(s, i)
        if s[i[]] == '}'
            i[] = nextind(s, i[])
            return d
        end
        while true
            _json_space(s, i)
            k = _json_value(s, i)
            k isa String || throw(ArgumentError("invalid JSON: object key is not a string"))
            _json_space(s, i)
            s[i[]] == ':' || throw(ArgumentError("invalid JSON: expected ':'"))
            i[] = nextind(s, i[])
            d[k] = _json_value(s, i)
            _json_space(s, i)
            c = s[i[]]
            i[] = nextind(s, i[])
            c == '}' && return d
            c == ',' || throw(ArgumentError("invalid JSON: expected ',' or '}'"))
        end
    elseif c == '['
        a = Any[]
        i[] = nextind(s, i[])
        _json_space(s, i)
        if s[i[]] == ']'
            i[] = nextind(s, i[])
            return a
        end
        while true
            push!(a, _json_value(s, i))
            _json_space(s, i)
            c = s[i[]]
            i[] = nextind(s, i[])
            c == ']' && return a
            c == ',' || throw(ArgumentError("invalid JSON: expected ',' or ']'"))
        end
    elseif c == '"'
        io = IOBuffer()
        i[] = nextind(s, i[])
        while true
            c = s[i[]]
            i[] = nextind(s, i[])
            c == '"' && break
            if c == '\\'
                e = s[i[]]
                i[] = nextind(s, i[])
                if e == 'u'
                    write(io, Char(parse(UInt16, s[i[]:i[]+3]; base=16)))
                    i[] += 4
                else
                    write(io, get(Dict('n' => '\n', 't' => '\t', 'r' => '\r', 'b' => '\b', 'f' => '\f'), e, e))
                end
            else
                write(io, c)
            end
        end
        return String(take!(io))
    elseif startswith(SubString(s, i[]), "true")
        i[] += 4
        return true
    elseif startswith(SubString(s, i[]), "false")
        i[] += 5
        return false
    elseif startswith(SubString(s, i[]), "null")
        i[] += 4
        return nothing
    else
        j = i[]
        while j <= lastindex(s) && (isdigit(s[j]) || s[j] in "+-.eE")
            j += 1
        end
        t = s[i[]:j-1]
        isempty(t) && throw(ArgumentError("invalid JSON at position $(i[])"))
        i[] = j
        v = tryparse(Int, t)
        return v === nothing ? parse(Float64, t) : v
    end
end

# ---------------------------------------------------------------------------
# gzip, through zlib's inflate (as R's gzcon)

mutable struct _ZStream
    next_in::Ptr{UInt8}
    avail_in::Cuint
    total_in::Culong
    next_out::Ptr{UInt8}
    avail_out::Cuint
    total_out::Culong
    msg::Ptr{UInt8}
    state::Ptr{Cvoid}
    zalloc::Ptr{Cvoid}
    zfree::Ptr{Cvoid}
    opaque::Ptr{Cvoid}
    data_type::Cint
    adler::Culong
    reserved::Culong
end
_ZStream() = _ZStream(C_NULL, 0, 0, C_NULL, 0, 0, C_NULL, C_NULL, C_NULL, C_NULL, C_NULL, 0, 0, 0)

"""The decompressed contents of a gzip file (all members, as R's gzcon reads them)."""
function _gunzip(path::AbstractString)
    input = read(path)
    out = UInt8[]
    isempty(input) && return out
    z = _ZStream()
    version = ccall((:zlibVersion, libz), Cstring, ())
    # windowBits 15 + 32: detect a gzip or zlib header
    ret = ccall((:inflateInit2_, libz), Cint, (Ref{_ZStream}, Cint, Cstring, Cint), z, 47, version, sizeof(_ZStream))
    ret == 0 || throw(ErrorException("zlib inflateInit2 failed ($ret)"))
    buf = Vector{UInt8}(undef, 1 << 20)
    try
        GC.@preserve input buf begin
            z.next_in = pointer(input)
            z.avail_in = length(input)
            while true
                z.next_out = pointer(buf)
                z.avail_out = length(buf)
                ret = ccall((:inflate, libz), Cint, (Ref{_ZStream}, Cint), z, 0)
                append!(out, view(buf, 1:length(buf)-z.avail_out))
                if ret == 1                       # Z_STREAM_END: another member?
                    z.avail_in == 0 && break
                    ccall((:inflateReset, libz), Cint, (Ref{_ZStream},), z) == 0 ||
                        throw(ErrorException("zlib inflateReset failed"))
                elseif ret != 0
                    msg = z.msg == C_NULL ? "" : unsafe_string(z.msg)
                    throw(ErrorException("$path: gzip data is corrupt (zlib $ret) $msg"))
                elseif z.avail_in == 0 && z.avail_out > 0
                    throw(ErrorException("$path: gzip data ends early"))
                end
            end
        end
    finally
        ccall((:inflateEnd, libz), Cint, (Ref{_ZStream},), z)
    end
    return out
end

# ---------------------------------------------------------------------------
# Shared pieces

"""
    splitGencodeTxNames(x; remove_version=true)

Split GENCODE transcript names, eight `|`-separated fields, into a data
frame with columns `EnsT`, `EnsG`, `HavG`, `HavT`, `TxName`, `GeneName`,
`AnnLength` and `Type` (edgeR's `splitGencodeTxNames`); with
`remove_version`, the version suffix of the Ensembl transcript and gene IDs
is removed.
"""
function splitGencodeTxNames(x::AbstractVector; remove_version::Bool=true)
    parts = map(x) do s
        p = String.(split(string(s), '|'))
        length(p) > 1 && isempty(p[end]) && pop!(p)     # R's strsplit drops one trailing ""
        p
    end
    k = maximum(length, parts)
    A = [j <= length(p) ? p[j] : "" for p in parts, j in 1:k]
    if remove_version
        for j in 1:min(2, k), i in axes(A, 1)
            A[i, j] = replace(A[i, j], r"\.[0-9]+" => ""; count=1)
        end
    end
    fields = ["EnsT", "EnsG", "HavG", "HavT", "TxName", "GeneName", "AnnLength", "Type"]
    cn = k <= 8 ? fields[1:k] : [fields; ["V$j" for j in 9:k]]
    return DataFrame(A, cn)
end

_is_gencode(name) = count(==('|'), name) >= 8

# .imputeEffectiveLengths: an effective length within 0.5 of the length is
# replaced by the gene's smallest other effective length (1 if none)
function _impute_effective_lengths(len::Vector{Float64}, eff::Matrix{Float64})
    out = copy(eff)
    for g in axes(eff, 1)
        bad = [len[g] - eff[g, j] < 0.5 for j in axes(eff, 2)]
        any(bad) || continue
        good = [eff[g, j] for j in axes(eff, 2) if !bad[j]]
        m = isempty(good) ? 1.0 : minimum(good)
        isfinite(m) || (m = 1.0)
        out[g, bad] .= m
    end
    return out
end

# The overdispersion of each transcript from its resampling sums, moderated
# towards a prior (catchSalmon, catchRSEM)
function _tx_overdispersion!(od::Vector{Float64}, df::Vector{Int})
    i = df .> 0
    if any(i)
        od[i] ./= df[i]
        dfprior = 3
        prior = rmedian(od[i]) / rqf(0.5, rmedian(Float64.(df[i])), dfprior)
        prior < 1 && (prior = 1.0)
        od[i] .= (dfprior * prior .+ df[i] .* od[i]) ./ (dfprior .+ df[i])
        od .= max.(od, 1.0)
        od[.!i] .= prior
    else
        fill!(od, NaN)
        prior = NaN
    end
    return prior
end

# The DGEList (or the components) of catchSalmon and catchRSEM
function _tx_result(counts, efflen, logefflen, annotation, txnames, samples, od, df, prior, types;
                    remove_version, dgelist, divide, offset_prior)
    ann = annotation
    ann.AveEffLen = exp.([rmean(view(logefflen, g, :)) for g in axes(logefflen, 1)])
    ann.Max2MinEffLen = [exp(maximum(view(logefflen, g, :)) - minimum(view(logefflen, g, :))) for g in axes(logefflen, 1)]
    ann.Overdispersion = od
    if !isempty(txnames) && _is_gencode(txnames[1])
        A = splitGencodeTxNames(txnames; remove_version)
        ann = hcat(ann, select(A, Not(filter(in(names(A)), ["EnsT", "AnnLength"]))); makeunique=true)
        txnames = A.EnsT
    end
    if divide
        if maximum(df; init=0) > 0
            counts = counts ./ od
        else
            @info "No bootstrap or Gibbs samples, so counts not divided"
        end
    end
    other = Dict{String,Any}("overdispersion_prior" => prior, "resample_type" => types, "divided_counts" => divide,
                             "effective_length" => efflen)
    if !dgelist
        return (counts=counts, effective_length=efflen, annotation=ann, rownames=txnames, colnames=samples,
                overdispersion_prior=prior, resample_type=types, divided_counts=divide)
    end
    y = EdgeR.DGEList(counts; genes=ann, rownames=txnames, colnames=samples)
    offset_prior && (y.offset_prior = logefflen .- [rmean(view(logefflen, g, :)) for g in axes(logefflen, 1)])
    merge!(y.other, other)
    return y
end

function _tsv_columns(path, wanted; optional=String[])
    hdr, rows = _read_delim(path)
    hdr === nothing && throw(ArgumentError("$path is empty"))
    col(name) = (j = findfirst(==(name), hdr); j === nothing ? nothing : [r[j] for r in rows])
    out = Dict{String,Vector{String}}()
    for w in wanted
        c = col(w)
        c === nothing && throw(ArgumentError("$path has no column $w"))
        out[w] = c
    end
    for w in optional
        c = col(w)
        c === nothing || (out[w] = c)
    end
    return out
end
_numbers(v) = [parse(Float64, s) for s in v]

# ---------------------------------------------------------------------------
# Salmon

"""
    catchSalmon(; parent_dir=nothing, sample_dirs=nothing, remove_version=true, DGEList=true,
                divide=true, impute_eff_len=true, offset_prior=true, verbose=true)

Read transcript counts from Salmon output (edgeR's `catchSalmon`), one
directory per sample with `quant.sf` and `aux_info/`, and estimate each
transcript's overdispersion from Salmon's bootstrap or Gibbs samples
(`aux_info/bootstrap/bootstraps.gz`). `sample_dirs` defaults to the
directories of `parent_dir` (default `"."`) that contain `aux_info`.

With `divide` the counts are divided by the overdispersions, so that they
behave like negative binomial counts in downstream analyses. Returns a
[`DGEList`](@ref) whose `genes` have `Length`, `AveEffLen`,
`Max2MinEffLen` and `Overdispersion` (plus the fields of GENCODE transcript
names, which are split as by [`splitGencodeTxNames`](@ref)), with
`offset_prior` from the effective lengths (if `offset_prior`) and
`other["overdispersion_prior"]`, `other["resample_type"]`,
`other["divided_counts"]` and `other["effective_length"]`. With
`DGEList = false`, a named tuple of those components instead. With
`impute_eff_len`, effective lengths that equal the transcript length are
replaced by the transcript's smallest other effective length.
"""
function catchSalmon(; parent_dir=nothing, sample_dirs=nothing, remove_version::Bool=true, DGEList::Bool=true,
                     divide::Bool=true, impute_eff_len::Bool=true, offset_prior::Bool=true, verbose::Bool=true)
    parent_dir isa AbstractVector && length(parent_dir) > 1 && throw(ArgumentError("parent_dir should be of length 1"))
    if sample_dirs === nothing
        pd = parent_dir === nothing ? "." : parent_dir
        sample_dirs = filter(d -> ispath(joinpath(pd, d, "aux_info")), readdir(pd))
    end
    sample_dirs = String[string(d) for d in sample_dirs]
    paths = parent_dir === nothing ? sample_dirs : [joinpath(parent_dir, d) for d in sample_dirs]
    nsamples = length(paths)
    nsamples == 0 && throw(ArgumentError("no Salmon output directories found"))

    types = fill("", nsamples)
    local counts, efflen, len, names, od, df
    for (j, path) in enumerate(paths)
        verbose && print("Reading ", basename(path), ", ")
        metafile = joinpath(path, "aux_info", "meta_info.json")
        quantfile = joinpath(path, "quant.sf")
        bootfile = joinpath(path, "aux_info", "bootstrap", "bootstraps.gz")
        if !isfile(quantfile)
            q = filter(f -> startswith(f, "quant.sf"), readdir(path))
            isempty(q) && throw(ArgumentError("quant.sf file not found at specified path"))
            quantfile = joinpath(path, q[1])
        end
        meta = _parse_json(read(metafile, String))
        ntx = get(meta, "num_targets", get(meta, "num_valid_targets", nothing))
        ntx === nothing && throw(ArgumentError("Can't find number of targets"))
        nboot = get(meta, "num_bootstraps", nothing)
        nboot === nothing && throw(ArgumentError("Can't find number of bootstraps"))
        # edgeR tests the wrong variable here and fails when samp_type is absent
        types[j] = string(get(meta, "samp_type", "bootstrap"))
        verbose && println(ntx, " transcripts, ", nboot, " ", types[j], " samples")

        q = _tsv_columns(quantfile, ["Name", "Length", "EffectiveLength", "NumReads"])
        length(q["Name"]) == ntx || throw(DimensionMismatch("$quantfile does not have $ntx transcripts"))
        if j == 1
            counts = zeros(ntx, nsamples)
            efflen = zeros(ntx, nsamples)
            df = zeros(Int, ntx)
            od = zeros(ntx)
            names = q["Name"]
            len = _numbers(q["Length"])
        end
        counts[:, j] = _numbers(q["NumReads"])
        efflen[:, j] = _numbers(q["EffectiveLength"])

        if nboot > 0
            bytes = _gunzip(bootfile)
            length(bytes) >= 8 * ntx * nboot || throw(DimensionMismatch("$bootfile has fewer than $nboot bootstrap samples"))
            boot = reshape(reinterpret(Float64, bytes[1:8*ntx*nboot]), ntx, nboot)
            for g in 1:ntx
                m = rmean(view(boot, g, :))
                m > 0 || continue
                od[g] += rsum((boot[g, b] - m)^2 for b in 1:nboot) / m
                df[g] += nboot - 1
            end
        end
    end

    impute_eff_len && (efflen = _impute_effective_lengths(len, efflen))
    logefflen = log.(efflen)
    prior = _tx_overdispersion!(od, df)
    return _tx_result(counts, efflen, logefflen, DataFrame(Length=len), names, basename.(paths), od, df, prior, types;
                      remove_version, dgelist=DGEList, divide, offset_prior)
end

# ---------------------------------------------------------------------------
# RSEM

"""
    catchRSEM(; parent_dir=nothing, files=nothing, ngibbs=100, remove_version=true, DGEList=true,
              divide=true, offset_prior=true, verbose=true)

Read transcript counts from RSEM's `*.isoforms.results` files (edgeR's
`catchRSEM`), by default every such file in `parent_dir`, and estimate each
transcript's overdispersion from RSEM's Gibbs posterior means and standard
deviations (`ngibbs` Gibbs samples per file, RSEM's `--calc-pme`). The
result is as for [`catchSalmon`](@ref); library names are the file names
without `.isoforms.results`.
"""
function catchRSEM(; parent_dir=nothing, files=nothing, ngibbs=100, remove_version::Bool=true, DGEList::Bool=true,
                   divide::Bool=true, offset_prior::Bool=true, verbose::Bool=true)
    pd = parent_dir === nothing ? "." : parent_dir
    files = files === nothing ? filter(f -> endswith(f, ".isoforms.results"), readdir(pd)) : String[string(f) for f in files]
    nsamples = length(files)
    nsamples < 1 && throw(ArgumentError("No isoforms.results files"))
    files = [joinpath(pd, f) for f in files]
    ngibbs = ngibbs isa Real ? fill(Int(ngibbs), nsamples) : Int.(collect(ngibbs))[mod1.(1:nsamples, length(ngibbs))]
    types = fill("gibbs", nsamples)

    local counts, efflen, len, names, od, df
    for (j, file) in enumerate(files)
        verbose && print("Reading ", file, ", ")
        isfile(file) || throw(ArgumentError("isoforms.results file not found at specified path"))
        q = _tsv_columns(file, ["transcript_id", "length", "effective_length"];
                         optional=["expected_count", "posterior_mean_count", "posterior_standard_deviation_of_count"])
        haskey(q, "expected_count") || throw(ArgumentError("File doesn't contain expected_count column"))
        ntx = length(q["transcript_id"])
        if j == 1
            counts = zeros(ntx, nsamples)
            efflen = zeros(ntx, nsamples)
            df = zeros(Int, ntx)
            od = zeros(ntx)
            names = q["transcript_id"]
            len = _numbers(q["length"])
        end
        counts[:, j] = _numbers(q["expected_count"])
        efflen[:, j] = _numbers(q["effective_length"])
        ng = ngibbs[j]
        verbose && println(ntx, " transcripts, ", ng, " Gibbs samples")
        haskey(q, "posterior_mean_count") && haskey(q, "posterior_standard_deviation_of_count") || (ng = 0)
        if ng > 0
            M = _numbers(q["posterior_mean_count"])
            S = _numbers(q["posterior_standard_deviation_of_count"])
            for g in 1:ntx
                M[g] > 0 || continue
                od[g] += (ng - 1) * S[g]^2 / M[g]
                df[g] += ng - 1
            end
        end
    end

    logefflen = log.(efflen)
    logefflen[isinf.(logefflen)] .= log(1e-8)
    prior = _tx_overdispersion!(od, df)
    samples = removeExt(removeExt(basename.(files)))
    return _tx_result(counts, efflen, logefflen, DataFrame(Length=len), names, samples, od, df, prior, types;
                      remove_version, dgelist=DGEList, divide, offset_prior)
end
