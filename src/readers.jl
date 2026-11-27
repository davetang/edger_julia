# SPDX-License-Identifier: GPL-2.0-or-later
#
# Reading counts from files: limma's removeExt, edgeR's readDGE
# (R/readDGE.R) and featureCounts2DGEList (R/featureCounts2DGEList.R), the
# latter reading featureCounts' text output instead of Rsubread's R list.

"""
    removeExt(x; sep=".")

limma's `removeExt`: drop the extension (the text after the last `sep`)
from every name, but only when all names share the same extension;
otherwise the names come back unchanged.
"""
function removeExt(x::AbstractVector; sep::AbstractString=".")
    x = String[string(s) for s in x]
    # limma checks for `sep` as a regular expression here (so the default "."
    # passes for any non-empty name) and as plain text below
    count(s -> occursin(Regex(sep), s), x) < length(x) && return x
    re = Regex("(.*)\\Q" * sep * "\\E(.*)\$")
    ext = [(m = match(re, s); m === nothing ? s : String(m[2])) for s in x]
    all(==(ext[1]), ext) || return x
    return [(m = match(re, s); m === nothing ? s : String(m[1])) for s in x]
end

# A delimited text file as read.delim reads it: blank lines skipped, fields
# split on `sep`, surrounding double quotes removed. Returns the header (or
# `nothing`) and the rows as vectors of fields.
function _read_delim(path::AbstractString; header::Bool=true, sep='\t', skip::Integer=0,
                     comment::Union{Nothing,Char}=nothing)
    rows = Vector{Vector{String}}()
    hdr = nothing
    for (k, line) in enumerate(eachline(path))
        k <= skip && continue
        line = chomp(line)
        isempty(strip(line)) && continue
        comment !== nothing && startswith(line, comment) && continue
        fields = [_unquote(f) for f in split(line, sep)]
        if header && hdr === nothing
            hdr = fields
        else
            push!(rows, fields)
        end
    end
    return hdr, rows
end

_unquote(f) = (length(f) >= 2 && startswith(f, '"') && endswith(f, '"')) ? String(f[2:end-1]) : String(f)

function _delim_column(hdr, rows, col, path)
    j = col isa Integer ? Int(col) :
        hdr === nothing ? throw(ArgumentError("column names need a header line in $path")) :
        something(findfirst(==(String(col)), hdr), 0)
    j >= 1 || throw(ArgumentError("column $(repr(col)) not found in $path"))
    return [j <= length(r) ? r[j] : "" for r in rows]
end

function _parse_count(s::AbstractString, path)
    s == "NA" && return NaN
    v = tryparse(Float64, s)
    v === nothing && throw(ArgumentError("count $(repr(s)) in $path is not a number"))
    return v
end

"""
    readDGE(files; path=nothing, columns=(1, 2), group=nothing, labels=nothing,
            header=true, sep='\\t', skip=0)

Read one count file per library and collate them into a [`DGEList`](@ref)
(edgeR's `readDGE`). Each file is a delimited table with the feature names
in column `columns[1]` and the counts in `columns[2]` (numbers or header
names). Features missing from a file get zero counts. `files` is a vector of
file names (relative to `path` if given) or a `DataFrame` with a `files`
column and any other sample information (including `group`). Library names
are `labels`, by default the file names with their common extension removed
([`removeExt`](@ref)).

Files without a header line, such as htseq-count output, need
`header = false`. Feature names starting with `_` (htseq-count's summary
lines such as `__no_feature`) are kept as counts and reported.
"""
function readDGE(files; path=nothing, columns=(1, 2), group=nothing, labels=nothing,
                 header::Bool=true, sep='\t', skip::Integer=0)
    if files isa AbstractDataFrame
        samples = DataFrame(files; copycols=true)
        hasproperty(samples, :files) || throw(ArgumentError("file names not found"))
        samples.files = String[string(f) for f in samples.files]
    else
        samples = DataFrame(files=String[string(f) for f in files])
    end
    labels = labels === nothing ? removeExt(samples.files) : String[string(l) for l in labels]
    nfiles = nrow(samples)
    length(labels) == nfiles || throw(DimensionMismatch("need one label per file"))

    taglist = Vector{Vector{String}}(undef, nfiles)
    countlist = Vector{Vector{Float64}}(undef, nfiles)
    for (k, fn) in enumerate(samples.files)
        path === nothing || (fn = joinpath(path, fn))
        hdr, rows = _read_delim(fn; header, sep, skip)
        tags = _delim_column(hdr, rows, columns[1], fn)
        if !allunique(tags)
            ndup = length(tags) - length(unique(tags))
            throw(ArgumentError("There are $ndup repeated row names in $fn. Row names must be unique."))
        end
        taglist[k] = tags
        countlist[k] = [_parse_count(s, fn) for s in _delim_column(hdr, rows, columns[2], fn)]
    end

    # Collate counts for unique tags, in order of first appearance
    tags = unique(reduce(vcat, taglist))
    index = Dict(t => i for (i, t) in enumerate(tags))
    counts = zeros(length(tags), nfiles)
    for k in 1:nfiles, (t, c) in zip(taglist[k], countlist[k])
        counts[index[t], k] = c
    end

    meta = filter(t -> startswith(t, '_'), tags)
    isempty(meta) || @info "Meta tags detected: " * join(meta, ", ")

    return DGEList(counts; samples, group, rownames=tags, colnames=labels)
end

"""
    featureCounts2DGEList(file; summary=file * ".summary", verbose=true)

Read the output file of featureCounts (Subread) into a [`DGEList`](@ref),
converting it as edgeR's `featureCounts2DGEList` converts Rsubread's
`featureCounts()` result:

- Library names are the column names of the counts, with up to two common
  extensions removed (`"s1.sorted.bam"` becomes `"s1"`).
- `samples.PropAssigned` is the proportion of reads assigned, from the
  summary file (skipped when the default summary file does not exist, or
  with `summary = nothing`).
- Gene-level (meta-feature) counts keep the first chromosome, start and
  strand and the last end of each gene; feature-level counts (`-f`), where
  gene IDs repeat, get row names `<GeneID>.e<k>` with exons numbered in
  genomic order and an `Exon` column, and are sorted by chromosome and start.
- Columns added by `--extraAttributes` are kept in `genes`.

Junction counts (`-J`) are not read.
"""
function featureCounts2DGEList(file::AbstractString; summary=file * ".summary", verbose::Bool=true)
    hdr, rows = _read_delim(file; comment='#')
    hdr === nothing && throw(ArgumentError("$file is empty"))
    fixed = ["Geneid", "Chr", "Start", "End", "Strand", "Length"]
    (length(hdr) > 6 && hdr[1:6] == fixed) ||
        throw(ArgumentError("$file is not featureCounts output: expected columns " * join(fixed, ", ") * " then the counts"))

    stat = nothing
    if summary !== nothing && (isfile(summary) || summary != file * ".summary")
        shdr, srows = _read_delim(summary)
        (shdr === nothing || length(shdr) < 2) && throw(ArgumentError("$summary is not a featureCounts summary"))
        stat = (names=shdr[2:end], status=[r[1] for r in srows],
                values=[parse(Float64, r[j]) for r in srows, j in 2:length(shdr)])
    end
    # Sample columns are the last ones (featureCounts puts extra attributes
    # after Length); the summary says how many there are
    nsam = stat === nothing ? length(hdr) - 6 : length(stat.names)
    nsam <= length(hdr) - 6 || throw(ArgumentError("$summary has more samples than $file"))
    sc = length(hdr)-nsam+1:length(hdr)
    stat === nothing || hdr[sc] == stat.names ||
        throw(ArgumentError("the samples in $summary differ from those in $file"))

    cells = [length(r) >= length(hdr) ? r[j] : "" for r in rows, j in sc]
    vals = [_parse_count(s, file) for s in cells]
    counts = all(isinteger, vals) ? Int.(vals) : vals
    annotation = DataFrame(GeneID=[r[1] for r in rows], Chr=[r[2] for r in rows],
                           Start=[r[3] for r in rows], End=[r[4] for r in rows],
                           Strand=[r[5] for r in rows], Length=[parse(Int, r[6]) for r in rows])
    for j in 7:first(sc)-1
        annotation[!, hdr[j]] = [r[j] for r in rows]
    end
    return _featurecounts_dgelist(counts, annotation, stat, hdr[sc])
end

# The conversion in featureCounts2DGEList.R, from the parsed pieces
function _featurecounts_dgelist(counts, annotation::DataFrame, stat, sample_names)
    sample_names = removeExt(removeExt(sample_names))
    samples = nothing
    if stat !== nothing
        S = permutedims(stat.values)                       # samples × statuses
        samples = DataFrame(PropAssigned=S[:, 1] ./ rowsums(S))
    end

    gid = annotation.GeneID
    dup = !allunique(gid)
    multiple = any(s -> occursin(';', s), annotation.Start)
    multiple && dup && throw(ArgumentError("Meta-feature counts should have unique row.names"))
    ann = select(annotation, Not(:GeneID))

    # Meta-features (genes): collapse the exon coordinates
    if multiple
        z = split.(ann.Chr, ';')
        z1, z2 = first.(z), last.(z)
        ann.Chr = [a == b ? String(a) : string(a, ';', b) for (a, b) in zip(z1, z2)]
        ann.Start = [parse(Int, first(split(s, ';'))) for s in ann.Start]
        ann.End = [parse(Int, last(split(s, ';'))) for s in ann.End]
        ann.Strand = [String(first(split(s, ';'))) for s in ann.Strand]
        return DGEList(counts; genes=ann, samples, rownames=gid, colnames=sample_names)
    end

    ann.Start = parse.(Int, ann.Start)
    ann.End = parse.(Int, ann.End)
    dup || return DGEList(counts; genes=ann, samples, rownames=gid, colnames=sample_names)

    # Features within meta-features (exons): number the exons of each gene
    # in genomic order, then sort everything in genomic order
    genes = copy(annotation)
    genes.Start = ann.Start
    genes.End = ann.End
    o = sort(collect(1:nrow(genes)); alg=MergeSort,
             by=i -> (genes.GeneID[i], genes.Chr[i], genes.Start[i]))
    counts = counts[o, :]
    genes = genes[o, :]
    exon = ones(Int, length(o))
    for i in 2:length(o)
        genes.GeneID[i] == genes.GeneID[i-1] && (exon[i] = exon[i-1] + 1)
    end
    genes.Exon = exon
    rn = string.(genes.GeneID, ".e", exon)
    o = sort(collect(1:nrow(genes)); alg=MergeSort, by=i -> (genes.Chr[i], genes.Start[i]))
    return DGEList(counts[o, :]; genes=genes[o, :], samples, rownames=rn[o], colnames=sample_names)
end
