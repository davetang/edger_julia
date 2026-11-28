# SPDX-License-Identifier: GPL-2.0-or-later
#
# Over-representation analysis of DE genes: limma 4.0.0's kegga and goana
# (R/kegga.R, R/goana.R; topKEGG, topGO, getGeneKEGGLinks,
# getKEGGPathwayNames) with edgeR's methods for test results (R/kegga.R,
# R/goana.R), and R's phyper and dhyper (nmath/phyper.c, dhyper.c).
# Original authors: Gordon Smyth, Yifang Hu and Yunshun Chen.
#
# goana in limma reads Bioconductor's GO.db and org.*.eg.db annotation
# packages, which have no Julia equivalent: here the gene-to-GO annotation is
# given as a table. The adjustment for a covariate such as gene length
# (`covariate`, `null.prob`) uses Wallenius' noncentral hypergeometric
# distribution (wallenius.jl).

# ---------------------------------------------------------------------------
# The hypergeometric distribution

"""R's `dhyper(x, r, b, n)`: `x` red balls in `n` drawn from `r` red and `b` black."""
function rdhyper(x::Real, r::Real, b::Real, n::Real; log_p::Bool=false)
    (isnan(x) || isnan(r) || isnan(b) || isnan(n)) && return NaN
    (r < 0 || b < 0 || n < 0 || n > r + b) && return NaN
    x < 0 && return _d0(log_p)
    isinteger(x) || return _d0(log_p)
    x, r, b, n = Float64(x), round(Float64(r)), round(Float64(b)), round(Float64(n))
    (n < x || r < x || n - x > b) && return _d0(log_p)
    n == 0 && return x == 0 ? _d1(log_p) : _d0(log_p)
    p = n / (r + b)
    q = (r + b - n) / (r + b)
    p1 = _dbinom_raw(x, r, p, q, log_p)
    p2 = _dbinom_raw(n - x, b, p, q, log_p)
    p3 = _dbinom_raw(n, r + b, p, q, log_p)
    return log_p ? p1 + p2 - p3 : p1 * p2 / p3
end

# phyper(x, NR, NB, n) / dhyper(x, NR, NB, n), for x * (NR + NB) <= n * NR
# (R sums in long double: a compensated sum here)
function _pdhyper(x, NR, NB, n, log_p)
    s = 0.0
    c = 0.0
    term = 1.0
    while x > 0 && term >= eps() * s
        term *= x * (NB - n + x) / (n + 1 - x) / (NR + 1 - x)
        t = s + term
        c += abs(s) >= abs(term) ? (s - t) + term : (term - t) + s
        s = t
        x -= 1
    end
    ss = s + c
    return log_p ? log1p(ss) : 1 + ss
end

"""R's `phyper(x, NR, NB, n)`: the hypergeometric distribution function."""
function rphyper(x::Real, NR::Real, NB::Real, n::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(NR) || isnan(NB) || isnan(n)) && return NaN
    x = floor(Float64(x) + 1e-7)
    NR, NB, n = round(Float64(NR)), round(Float64(NB)), round(Float64(n))
    (NR < 0 || NB < 0 || !isfinite(NR + NB) || n < 0 || n > NR + NB) && return NaN
    if x * (NR + NB) > n * NR
        NR, NB = NB, NR                     # swap tails
        x = n - x - 1
        lower_tail = !lower_tail
    end
    (x < 0 || x < n - NB) && return _dt0(lower_tail, log_p)
    (x >= NR || x >= n) && return _dt1(lower_tail, log_p)
    d = rdhyper(x, NR, NB, n; log_p)
    ((!log_p && d == 0) || (log_p && d == -Inf)) && return _dt0(lower_tail, log_p)
    pd = _pdhyper(x, NR, NB, n, log_p)
    if log_p
        v = d + pd
        return lower_tail ? v : _log1mexp(v)
    end
    v = d * pd
    return lower_tail ? v : 0.5 - v + 0.5
end

# ---------------------------------------------------------------------------
# KEGG annotation from the KEGG REST service

# A two-column table read from a URL (or file) as read.table(sep = "\t")
function _read_kegg_table(url)
    text = read(Downloads.download(url), String)
    rows = [split(l, '\t') for l in split(text, '\n') if !isempty(strip(l))]
    return String[r[1] for r in rows], String[length(r) > 1 ? r[2] : "" for r in rows]
end

# limma's .removePrefix: drop "hsa:" or "path:" if the first value has one
function _remove_prefix(x::Vector{String}; split=":")
    isempty(x) && return x
    s = Base.split(x[1], split)
    length(s) > 1 || return x
    n = length(s[1])
    return [v[n+2:end] for v in x]
end

const _KEGG_REST = "https://rest.kegg.jp"

"""
    getGeneKEGGLinks(species_KEGG="hsa"; convert=false)

limma's `getGeneKEGGLinks`: the gene-to-pathway links of a KEGG species
(`"hsa"`, `"mmu"`, ...), downloaded from the KEGG REST service, as a
DataFrame with `GeneID` and `PathwayID`. With `convert`, KEGG gene IDs are
converted to Entrez Gene IDs (not needed for human, mouse, rat and chimp).
"""
function getGeneKEGGLinks(species_KEGG::AbstractString="hsa"; convert::Bool=false, base_url=_KEGG_REST)
    g, p = _read_kegg_table("$base_url/link/pathway/$species_KEGG")
    convert && species_KEGG in ("hsa", "mmu", "rno", "ptr") && (convert = false)
    if convert
        entrez, kegg = _read_kegg_table("$base_url/conv/$species_KEGG/ncbi-geneid")
        index = Dict(k => e for (e, k) in zip(entrez, kegg))
        g = [get(index, v, missing) for v in g]
        keep = .!ismissing.(g)
        g, p = String.(g[keep]), p[keep]
    end
    return DataFrame(GeneID=_remove_prefix(g), PathwayID=_remove_prefix(p))
end

"""
    getKEGGPathwayNames(species_KEGG=nothing; remove_qualifier=false)

limma's `getKEGGPathwayNames`: KEGG pathway IDs and descriptions (for one
species if given), downloaded from the KEGG REST service. With
`remove_qualifier`, the species qualifier (`" - Homo sapiens (human)"`) is
removed from the descriptions.
"""
function getKEGGPathwayNames(species_KEGG=nothing; remove_qualifier::Bool=false, base_url=_KEGG_REST)
    url = species_KEGG === nothing ? "$base_url/list/pathway" : "$base_url/list/pathway/$species_KEGG"
    id, name = _read_kegg_table(url)
    remove_qualifier && (name = removeExt(name; sep=" - "))
    return DataFrame(PathwayID=id, Description=name)
end

const _KEGG_SPECIES = Dict("Ag" => "aga", "At" => "ath", "Bt" => "bta", "Ce" => "cel", "Cf" => "cfa", "Dm" => "dme",
                           "Dr" => "dre", "EcK12" => "eco", "EcSakai" => "ecs", "Gg" => "gga", "Hs" => "hsa",
                           "Mm" => "mmu", "Mmu" => "mcc", "Pf" => "pfa", "Pt" => "ptr", "Rn" => "rno", "Ss" => "ssc",
                           "Xl" => "xla")

# ---------------------------------------------------------------------------
# The shared over-representation test

# The first two (or three) columns of an annotation table as strings, without
# the rows that have a missing value in the first two
function _annotation_columns(x, k=2)
    cols = [x isa AbstractDataFrame ? x[!, j] : x[:, j] for j in 1:k]
    ok = [!ismissing(cols[1][i]) && !ismissing(cols[2][i]) for i in eachindex(cols[1])]
    return [String[string(v) for v in c[ok]] for c in cols]
end
_two_columns(x) = Tuple(_annotation_columns(x, 2))

# de as named gene lists: one vector is a single list called "DE"
function _de_lists(de)
    if de isa NamedTuple || de isa AbstractDict || de isa AbstractVector{<:Pair}
        pairs_ = de isa NamedTuple ? collect(pairs(de)) : de isa AbstractDict ? collect(de) : de
        names_ = [strip(string(p.first)) for p in pairs_]
        lists = [unique(string.(collect(p.second))) for p in pairs_]
    else
        names_, lists = ["DE"], [unique(string.(collect(de)))]
    end
    for i in eachindex(names_)
        isempty(names_[i]) && (names_[i] = "DE$i")
    end
    return make_unique(String.(names_)), lists
end

# Overlap counts and Fisher p-values for each term (the code shared by
# kegga.default and goana.default)
function _overlap(lists, setnames, universe, geneid, termid; covariate=nothing, null_prob=nothing)
    NGenes = length(universe)
    NGenes < 1 && throw(ArgumentError("No annotated genes found in universe"))
    uset = Set(universe)
    lists = [filter(in(uset), l) for l in lists]
    # the trend of DE in the covariate, all lists together
    if covariate !== nothing
        null_prob === nothing || @info "null_prob being recomputed from covariate"
        allde = Set(reduce(vcat, lists; init=String[]))
        isDE = [g in allde for g in universe]
        if any(isDE)
            null_prob = goanaTrend(isDE, covariate)
        else
            @info "No DE genes"
            null_prob = nothing
        end
    end
    keep = [g in uset for g in geneid]
    any(keep) || throw(ArgumentError("Pathways do not overlap with universe"))
    geneid, termid = geneid[keep], termid[keep]
    terms = unique(termid)                                   # rowsum(reorder = FALSE)
    tindex = Dict(t => i for (i, t) in enumerate(terms))
    S = zeros(length(terms), length(lists) + 1)
    isde = [Set(l) for l in lists]
    for (g, t) in zip(geneid, termid)
        i = tindex[t]
        S[i, 1] += 1
        for s in eachindex(lists)
            g in isde[s] && (S[i, s+1] += 1)
        end
    end
    nde = length.(lists)
    if null_prob === nothing
        # Fisher's exact test
        P = [rphyper(S[i, 1+j] - 0.5, nde[j], NGenes - nde[j], S[i, 1]; lower_tail=false)
             for i in axes(S, 1), j in eachindex(lists)]
    else
        # Wallenius' test: the odds of DE for the term's genes against the rest
        pp = Dict(zip(universe, null_prob))
        PP = zeros(length(terms))
        for (g, t) in zip(geneid, termid)
            PP[tindex[t]] += pp[g]
        end
        SumPP = rsum(null_prob)
        M2 = NGenes .- S[:, 1]
        Odds = PP ./ (SumPP .- PP) .* M2 ./ S[:, 1]
        P = Matrix{Float64}(undef, length(terms), length(lists))
        foreach_chunk(length(terms)) do rows
            for i in rows, j in eachindex(lists)
                P[i, j] = _wnc_upper(Int(S[i, 1+j]), Int(S[i, 1]), Int(M2[i]), nde[j], Odds[i])
            end
        end
    end
    out = DataFrame(rownames=terms, N=Int.(S[:, 1]))
    for (j, s) in enumerate(setnames)
        out[!, s] = Int.(S[:, 1+j])
    end
    for (j, s) in enumerate(setnames)
        out[!, column_label("P.$s")] = P[:, j]
    end
    return out, geneid, termid
end

"""
    kegga(de; universe=nothing, restrict_universe=false, species="Hs", species_KEGG=nothing,
          convert=false, gene_pathway=nothing, pathway_names=nothing)
    kegga(res::Union{DGELRT,DGEExact}; geneid=nothing, FDR=0.05, <the same keywords>)

KEGG pathway over-representation analysis (limma's `kegga`, with edgeR's
methods for test results): for each pathway, Fisher's exact test of whether
the DE genes are over-represented in it. `de` is a vector of gene IDs or
several named lists (a `NamedTuple`, `Dict` or `name => genes` pairs); for
a test result the DE genes at `FDR` are split into `Up` and `Down` (or kept
together for a test of several coefficients), with all its genes
(`geneid`: names, a column of `genes`, or a vector) as the universe.

`gene_pathway` (gene IDs, pathway IDs) and `pathway_names` (pathway IDs,
descriptions) are tables, as limma takes them; if not given they are
downloaded from KEGG ([`getGeneKEGGLinks`](@ref),
[`getKEGGPathwayNames`](@ref)) for `species` (`"Hs"`, `"Mm"`, ... or a KEGG
code in `species_KEGG`). Returns a DataFrame with `rownames` (pathway IDs),
`Pathway`, `N`, the DE counts and the p-values (`P_Up`, ...); see
[`topKEGG`](@ref).

Genes more often found DE because of their length or abundance, say, are
allowed for with `covariate`, one value per gene of `universe` (for a test
result: `trend = true` for its `logCPM`, or the name of a column of
`genes`, or a vector): the probability of DE is a trend in it
([`goanaTrend`](@ref)), or `null_prob` gives it directly, and the tests
use Wallenius' noncentral hypergeometric distribution instead of Fisher's
exact test.
"""
function kegga(de; universe=nothing, restrict_universe::Bool=false, species="Hs", species_KEGG=nothing,
               convert::Bool=false, gene_pathway=nothing, pathway_names=nothing, null_prob=nothing, covariate=nothing)
    setnames, lists = _de_lists(de)
    if species_KEGG === nothing && (gene_pathway === nothing || pathway_names === nothing)
        haskey(_KEGG_SPECIES, String(species)) || throw(ArgumentError("unknown species $species"))
        species_KEGG = _KEGG_SPECIES[String(species)]
    end
    gp = gene_pathway === nothing ? getGeneKEGGLinks(species_KEGG; convert) : gene_pathway
    size(gp, 2) < 2 && throw(ArgumentError("gene_pathway must have at least 2 columns"))
    geneid, pathid = _two_columns(gp)
    keep = .!nonunique_flags(string.(geneid, ".", pathid))
    geneid, pathid = geneid[keep], pathid[keep]
    pn = pathway_names === nothing ? getKEGGPathwayNames(species_KEGG; remove_qualifier=true) : pathway_names
    size(pn, 2) < 2 && throw(ArgumentError("pathway_names must have at least 2 columns"))
    pnid, pnname = _two_columns(pn)

    if universe === nothing
        universe = unique(geneid)
        if !(null_prob === nothing && covariate === nothing)
            @info "Ignoring covariate and null_prob because universe not set"
            null_prob = covariate = nothing
        end
    else
        universe, covariate, null_prob = _check_universe(universe, covariate, null_prob)
        if restrict_universe
            i = in(Set(geneid)).(universe)
            universe = universe[i]
            covariate === nothing || (covariate = covariate[i])
            null_prob === nothing || (null_prob = null_prob[i])
        end
        # replicated universe entries: covariate and null_prob averaged
        if !allunique(universe)
            u = unique(universe)
            covariate === nothing || (covariate = _average_by(universe, covariate, u))
            null_prob === nothing || (null_prob = _average_by(universe, null_prob, u))
            universe = u
        end
    end
    out, _, _ = _overlap(lists, setnames, universe, geneid, pathid; covariate, null_prob)
    m = Dict(p => n for (p, n) in Iterators.reverse(collect(zip(pnid, pnname))))
    insertcols!(out, 2, :Pathway => [get(m, p, missing) for p in out.rownames])
    return out
end

# duplicated(): true for repeats after the first
function nonunique_flags(x)
    seen = Set{eltype(x)}()
    return [(v in seen) || (push!(seen, v); false) for v in x]
end

"""
    goana(de; universe=nothing, gene_go, go_terms=nothing)
    goana(res::Union{DGELRT,DGEExact}; geneid=nothing, FDR=0.05, gene_go, go_terms=nothing)

Gene ontology over-representation analysis (limma's `goana`, with edgeR's
methods for test results): as [`kegga`](@ref), for GO terms. limma reads the
annotation from Bioconductor's GO.db and org.*.eg.db packages; here it is a
table, `gene_go`, with gene IDs, GO IDs and ontologies (`"BP"`, `"CC"`,
`"MF"`), in which genes are annotated to every term they belong to,
ancestors included (org.*.eg.db's GO2ALLEGS mapping), and optionally
`go_terms` (GO IDs, term names). The universe defaults to the annotated
genes, and is restricted to them. Returns a DataFrame with `rownames` (GO
IDs), `Term`, `Ont`, `N`, the DE counts and the p-values; see
[`topGO`](@ref). `covariate`, `null_prob` and `trend` (for a test result)
are as for [`kegga`](@ref).
"""
function goana(de; universe=nothing, gene_go, go_terms=nothing, null_prob=nothing, covariate=nothing)
    setnames, lists = _de_lists(de)
    size(gene_go, 2) < 3 && throw(ArgumentError("gene_go must have 3 columns: gene ID, GO ID and ontology"))
    geneid, goid, ont = _annotation_columns(gene_go, 3)
    keep = .!nonunique_flags(string.(geneid, ".", goid))
    geneid, goid, ont = geneid[keep], goid[keep], ont[keep]
    annotated = Set(geneid)
    if universe === nothing
        universe = unique(geneid)
        if !(null_prob === nothing && covariate === nothing)
            @info "Ignoring covariate and null_prob because universe not set"
            null_prob = covariate = nothing
        end
    else
        universe, covariate, null_prob = _check_universe(universe, covariate, null_prob)
        i = .!nonunique_flags(universe) .& in(annotated).(universe)    # the first of each, annotated
        universe = universe[i]
        covariate === nothing || (covariate = covariate[i])
        null_prob === nothing || (null_prob = null_prob[i])
    end
    out, gid, tid = _overlap(lists, setnames, universe, geneid, goid; covariate, null_prob)
    first_ont = Dict{String,String}()
    for (t, o) in zip(goid, ont)
        haskey(first_ont, t) || (first_ont[t] = o)
    end
    insertcols!(out, 2, :Ont => [first_ont[t] for t in out.rownames])
    if go_terms !== nothing
        tid2, tname = _two_columns(go_terms)
        m = Dict(zip(tid2, tname))
        insertcols!(out, 2, :Term => [get(m, t, missing) for t in out.rownames])
    else
        insertcols!(out, 2, :Term => fill(missing, nrow(out)))
    end
    return out
end

# The universe as strings, without genes whose ID, covariate or null_prob is missing
function _check_universe(universe, covariate, null_prob)
    u = collect(universe)
    isempty(u) && throw(ArgumentError("No genes in universe"))
    lu = length(u)
    covariate === nothing || length(covariate) == lu ||
        throw(DimensionMismatch("universe and covariate must have same length"))
    null_prob === nothing || length(null_prob) == lu ||
        throw(DimensionMismatch("universe and null_prob must have same length"))
    bad(v) = v === nothing ? falses(lu) : [ismissing(x) || (x isa AbstractFloat && isnan(x)) for x in v]
    all(ismissing, u) && throw(ArgumentError("Gene IDs are all NA"))
    keep = .!(bad(u) .| bad(covariate) .| bad(null_prob))
    tofloat(v) = v === nothing ? nothing : Float64.(collect(v)[keep])
    return String[string(g) for g in u[keep]], tofloat(covariate), tofloat(null_prob)
end

# rowsum(v, group = universe, reorder = FALSE) / counts
function _average_by(universe, v, u)
    s = Dict{String,Float64}()
    c = Dict{String,Int}()
    for (g, x) in zip(universe, v)
        s[g] = get(s, g, 0.0) + x
        c[g] = get(c, g, 0) + 1
    end
    return [s[g] / c[g] for g in u]
end

# edgeR's kegga.DGELRT and goana.DGELRT: up and down DE genes at FDR
function _de_from_test(res, geneid, FDR)
    t = res.table
    ngenes = nrow(t)
    universe = geneid === nothing ? t.rownames :
               geneid isa AbstractString ? string.(res.genes[!, geneid]) : string.(collect(geneid))
    length(universe) == ngenes || throw(DimensionMismatch("geneid of incorrect length"))
    0 <= FDR <= 1 || throw(ArgumentError("FDR should be between 0 and 1."))
    sig = p_adjust(t.PValue; method="BH") .< FDR
    any(sig) || return nothing, universe
    dft = res isa DGELRT && res.df_test !== nothing ? first(res.df_test) : 1
    hasproperty(t, :logFC) && dft <= 1 || return universe[sig], universe
    return (Up=universe[sig .& (t.logFC .> 0)], Down=universe[sig .& (t.logFC .< 0)]), universe
end

for f in (:kegga, :goana)
    @eval function $f(res::Union{DGELRT,DGEExact}; geneid=nothing, FDR::Real=0.05, trend=false, kwargs...)
        haskey(kwargs, :universe) && throw(ArgumentError("$($f) defines its own universe"))
        trend === false || !haskey(kwargs, :covariate) || throw(ArgumentError("$($f) defines its own covariate"))
        covariate = if trend === false
            nothing
        elseif trend === true
            res.table.logCPM
        elseif trend isa AbstractString
            (res.genes !== nothing && hasproperty(res.genes, trend)) ||
                throw(ArgumentError("Column $trend not found in genes"))
            res.genes[!, trend]
        else
            length(trend) == nrow(res.table) ||
                throw(DimensionMismatch("If trend is numeric, then length must equal the number of genes"))
            trend
        end
        de, universe = _de_from_test(res, geneid, FDR)
        if de === nothing
            @info "No DE genes"
            return DataFrame()
        end
        covariate === nothing && return $f(de; universe, kwargs...)
        return $f(de; universe, covariate, kwargs...)
    end
end

# The minimum p-value over the selected gene lists
function _top_terms(results, nfixed, sort, number, p_value, by)
    nsets = (ncol(results) - 1 - nfixed) ÷ 2
    nsets < 1 && throw(ArgumentError("results has wrong number of columns"))
    setnames = names(results)[2+nfixed:1+nfixed+nsets]
    wanted = sort === nothing ? nothing : lowercase.(string.(sort isa AbstractString ? [sort] : collect(sort)))
    isort = wanted === nothing ? collect(1:nsets) : findall(in(wanted), lowercase.(setnames))
    isempty(isort) && throw(ArgumentError("sort column not found in results"))
    P = [minimum(results[i, 1+nfixed+nsets+k] for k in isort) for i in 1:nrow(results)]
    number = min(number, nrow(results))
    p_value < 1 && (number = min(number, count(<=(p_value), P)))
    number < 1 && return results[Int[], :]
    o = Base.sort(collect(1:nrow(results)); alg=MergeSort, by=i -> (P[i], results.N[i], by(i)))
    return results[o[1:number], :]
end

function _truncate!(v, n)
    n === nothing && return v
    n = clamp(Int(n), 5, 1000)
    for i in eachindex(v)
        ismissing(v[i]) && continue
        length(v[i]) > n - 3 && (v[i] = first(v[i], n - 3) * "...")
    end
    return v
end

"""
    topKEGG(results; sort=nothing, number=20, truncate_path=nothing, p_value=1)

limma's `topKEGG`: the top pathways of a [`kegga`](@ref) result, by the
smallest p-value over the gene lists named in `sort` (default all), then
`N` and the pathway name; at most `number`, with p-values up to `p_value`.
"""
function topKEGG(results::DataFrame; sort=nothing, number::Integer=20, truncate_path=nothing, p_value::Real=1)
    tab = _top_terms(results, 2, sort, number, p_value, i -> coalesce(results.Pathway[i], ""))
    tab.Pathway = _truncate!(copy(tab.Pathway), truncate_path)
    return tab
end

"""
    topGO(results; ontology=("BP", "CC", "MF"), sort=nothing, number=20, truncate_term=nothing, p_value=1)

limma's `topGO`: the top terms of a [`goana`](@ref) result for the given
ontologies, as [`topKEGG`](@ref) orders pathways.
"""
function topGO(results::DataFrame; ontology=("BP", "CC", "MF"), sort=nothing, number::Integer=20,
               truncate_term=nothing, p_value::Real=1)
    ont = unique(String.(collect(ontology isa AbstractString ? [ontology] : ontology)))
    all(in(("BP", "CC", "MF")), ont) || throw(ArgumentError("ontology must be BP, CC or MF"))
    length(ont) < 3 && (results = results[in(ont).(results.Ont), :])
    tab = _top_terms(results, 3, sort, number, p_value, i -> coalesce(results.Term[i], ""))
    tab.Term = _truncate!(copy(tab.Term), truncate_term)
    return tab
end
