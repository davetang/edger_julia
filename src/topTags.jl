# Port of edgeR 5.0.0: R/topTags.R and R/decidetestsDGE.R, and R's
# stats::p.adjust.
# Original authors: Mark Robinson, Davis McCarthy, Gordon Smyth, Yunshun Chen
# (topTags, last modified 9 Oct 2017); Davis McCarthy and the edgeR team
# (decideTests, last modified 26 Nov 2025).
#
# SPDX-License-Identifier: GPL-2.0-or-later

const FWER_METHODS = ("holm", "hochberg", "hommel", "bonferroni")
const FDR_METHODS = ("BH", "BY", "fdr")

"""
    p_adjust(p; method="BH", n=nothing)

R's `p.adjust`: adjust p-values for multiple testing. Methods are `"holm"`,
`"hochberg"`, `"hommel"`, `"bonferroni"`, `"BH"` (or `"fdr"`), `"BY"` and
`"none"`. Missing and NaN p-values are left as NaN and not counted; `n`
(the number of tests) defaults to the number of non-missing p-values.
"""
function p_adjust(p::AbstractVector; method="BH", n=nothing)
    method = String(method)
    method in (FWER_METHODS..., FDR_METHODS..., "none") ||
        throw(ArgumentError("unknown p-value adjustment method $(repr(method))"))
    method == "fdr" && (method = "BH")
    p0 = Float64[ismissing(x) ? NaN : Float64(x) for x in p]
    nna = .!isnan.(p0)
    q = p0[nna]
    lp = length(q)
    n === nothing && (n = lp)
    n >= lp || throw(ArgumentError("n must be at least the number of p-values"))
    n <= 1 && return p0
    (n == 2 && method == "hommel") && (method = "hochberg")

    adj = if method == "bonferroni"
        min.(1, n .* q)
    elseif method == "holm"
        o = r_order(q)
        min.(1, accumulate(max, (n + 1 .- (1:lp)) .* q[o]))[invperm(o)]
    elseif method == "hommel"
        pp = n > lp ? vcat(q, ones(n - lp)) : copy(q)
        o = r_order(pp)
        pp = pp[o]
        ro = invperm(o)
        q0 = minimum(n .* pp ./ (1:n))
        qq = fill(q0, n)
        pa = fill(q0, n)
        for j in (n-1):-1:2
            ij = 1:(n-j+1)
            i2 = (n-j+2):n
            q1 = minimum(j .* pp[i2] ./ (2:j))
            qq[ij] .= min.(j .* pp[ij], q1)
            qq[i2] .= qq[n-j+1]
            pa .= max.(pa, qq)
        end
        max.(pa, pp)[lp < n ? ro[1:lp] : ro]
    elseif method in ("hochberg", "BH", "BY")
        i = lp:-1:1
        o = r_order(q; decreasing=true)
        scale = method == "hochberg" ? (n + 1 .- i) :
                method == "BH" ? n ./ i :
                rsum(1 / k for k in 1:n) * n ./ i
        min.(1, accumulate(min, scale .* q[o]))[invperm(o)]
    else
        q
    end
    out = copy(p0)
    out[nna] = adj
    return out
end

"""
    DGEExact

Results of [`exactTest`](@ref): `table` (a DataFrame with `rownames`,
`logFC`, `logCPM`, `PValue`), `comparison` (the two groups compared, the
second relative to the first) and `genes`.
"""
struct DGEExact
    table::DataFrame
    comparison::Vector{String}
    genes::Union{Nothing,DataFrame}
end

Base.show(io::IO, x::DGEExact) =
    print(io, "DGEExact(", nrow(x.table), " genes, comparison: ", join(reverse(x.comparison), "-"), ")")

"""
    TopTags

The top-ranked genes from [`topTags`](@ref): `table` (a DataFrame),
`adjust_method`, `comparison` and `test`.
"""
struct TopTags
    table::DataFrame
    adjust_method::String
    comparison::Union{Nothing,String,Vector{String}}
    test::String
end

function Base.show(io::IO, ::MIME"text/plain", tt::TopTags)
    if tt.test == "exact"
        println(io, "Comparison of groups:  ", join(reverse(tt.comparison), "-"))
    else
        println(io, "Coefficient:  ", comparison_label(tt.comparison))
    end
    show(io, MIME("text/plain"), tt.table; summary=false, show_row_number=false)
end

_stat_columns(table::DataFrame) = filter(!=("rownames"), names(table))

"""
    topTags(object; n=10, adjust_method="BH", sort_by="PValue", p_value=1)

The `n` most significant genes from a test result (a [`DGELRT`](@ref) or
[`DGEExact`](@ref)),
with adjusted p-values in a column `FDR` (for `"BH"`, `"BY"`, `"fdr"`) or
`FWER` (for `"holm"`, `"hochberg"`, `"hommel"`, `"bonferroni"`). Gene
annotation is added after the `rownames` column. `sort_by` is `"PValue"`
(ties broken by larger fold change), `"logFC"` or `"none"`; genes with
adjusted p-value above `p_value` are dropped. Use `n=Inf` for all genes.
"""
function topTags(object::Union{DGELRT,DGEExact}; n::Real=10, adjust_method="BH", sort_by="PValue", p_value::Real=1)
    table = object.table
    test = object isa DGEExact ? "exact" : "glm"
    stats = _stat_columns(table)
    multiple = test == "glm" && length(stats) > 4
    n = min(n, nrow(table))
    n < 1 && throw(ArgumentError("No rows to output"))

    adjust_method = String(adjust_method)
    adjust_method in (FWER_METHODS..., FDR_METHODS..., "none") ||
        throw(ArgumentError("unknown adjust_method $(repr(adjust_method))"))
    sort_by = String(sort_by)
    sort_by == "p.value" && (sort_by = "PValue")
    sort_by in ("none", "PValue", "logFC") || throw(ArgumentError("sort_by must be \"PValue\", \"logFC\" or \"none\""))

    if multiple
        sort_by == "logFC" && @warn "Two or more logFC columns in DGELRT object. First logFC column used to rank by logFC."
        alfc = abs.(table[!, stats[1]])
    else
        alfc = abs.(hasproperty(table, :logFC) ? table.logFC : table.logOR)
    end

    o = sort_by == "logFC" ? r_order(alfc; decreasing=true) :
        sort_by == "PValue" ? r_order(table.PValue, -alfc) : collect(1:nrow(table))
    tab = table[o, :]

    adj = p_adjust(table.PValue; method=adjust_method)
    if adjust_method != "none"
        tab[!, adjust_method in FWER_METHODS ? "FWER" : "FDR"] = adj[o]
    end
    if object.genes !== nothing
        tab = hcat(tab[:, [:rownames]], object.genes[o, :], tab[:, Not(:rownames)]; makeunique=true)
    end
    if p_value < 1
        sig = adj[o] .<= p_value    # NaN compares false
        tab = tab[sig, :]
    end
    nrow(tab) < n && (n = nrow(tab))
    return TopTags(tab[1:Int(n), :], adjust_method, object.comparison, test)
end

"""
    decideTests(object; adjust_method="BH", p_value=0.05, lfc=0)

Classify each gene as up (`1`), down (`-1`) or not significant (`0`): the
adjusted p-value must be below `p_value` and the absolute log2 fold change
at least `lfc`. With several logFC columns (a multi-coefficient test) genes
are `1` (significant) or `0`, and `lfc` applies to the largest fold change.
Works on [`DGELRT`](@ref) and [`DGEExact`](@ref) results (for the latter,
edgeR 5.0.0 loses the direction and the `lfc` threshold; this is what it
intends).
"""
function decideTests(object::Union{DGELRT,DGEExact}; adjust_method="BH", p_value::Real=0.05, lfc::Real=0)
    table = object.table
    p = p_adjust(table.PValue; method=adjust_method)
    isDE = Int.(p .< p_value)
    if hasproperty(table, :logFC)
        logFC = table.logFC
        isDE[(isDE .!= 0) .& (logFC .< 0)] .= -1
        isDE[abs.(logFC) .< lfc] .= 0
    elseif lfc > 0
        cols = filter(c -> startswith(c, "logFC"), names(table))
        small = [all(abs(table[i, c]) < lfc for c in cols) for i in 1:nrow(table)]
        isDE[small] .= 0
    end
    return isDE
end
