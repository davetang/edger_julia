# SPDX-License-Identifier: GPL-2.0-or-later
#
# R's model.matrix for formulas given as strings (stats' terms.formula and
# modelmatrix in src/library/stats/src/model.c): treatment contrasts, the
# term ordering and the contrast-or-indicator rule of "Statistical Models in
# S" (Chambers and Hastie 1992, p. 38) as R implements it.

# A variable of the formula: a column of the data, as a factor or numeric
struct _MMVar
    label::String          # as written: group, `my var`, factor(num)
    column::String         # the data column
    asfactor::Bool         # factor(...) or as.factor(...)
end

# Tokens: names (bare or backquoted), numbers, and the operators ~ + - * : ( )
function _mm_tokens(s::AbstractString)
    toks = String[]
    i = firstindex(s)
    while i <= lastindex(s)
        c = s[i]
        if isspace(c)
            i = nextind(s, i)
        elseif c in "~+-*:()^."
            c in "^." && throw(ArgumentError("model_matrix: `$c` in formulas is not supported"))
            push!(toks, string(c))
            i = nextind(s, i)
        elseif c == '`'
            j = findnext('`', s, nextind(s, i))
            j === nothing && throw(ArgumentError("model_matrix: unmatched backquote in formula"))
            push!(toks, s[i:j])
            i = nextind(s, j)
        elseif isletter(c) || isdigit(c) || c == '_'
            j = i
            while j <= lastindex(s) && (isletter(s[j]) || isdigit(s[j]) || s[j] in "._")
                j = nextind(s, j)
            end
            push!(toks, s[i:prevind(s, j)])
            i = j
        else
            throw(ArgumentError("model_matrix: unexpected character $(repr(c)) in formula"))
        end
    end
    return toks
end

# Recursive descent over the right-hand side. An expression is a list of
# terms (each a sorted vector of variable indices; [] is the intercept) and
# a flag for intercept removal.
mutable struct _MMParser
    toks::Vector{String}
    pos::Int
    vars::Vector{_MMVar}
end
_peek(p::_MMParser) = p.pos <= length(p.toks) ? p.toks[p.pos] : ""
function _take!(p::_MMParser, t=nothing)
    tok = _peek(p)
    t === nothing || tok == t || throw(ArgumentError("model_matrix: expected `$t` in formula, found `$tok`"))
    p.pos += 1
    return tok
end

function _mm_var!(p::_MMParser, label, column, asfactor)
    k = findfirst(v -> v.label == label, p.vars)
    k === nothing || return k
    push!(p.vars, _MMVar(label, column, asfactor))
    return length(p.vars)
end

_unquote_name(t) = startswith(t, '`') ? t[2:end-1] : t

# R's syntactic names (make.names); R labels other variables `like this`
const _R_RESERVED = ("if", "else", "repeat", "while", "function", "for", "next", "break", "TRUE", "FALSE",
                     "NULL", "Inf", "NaN", "NA", "NA_integer_", "NA_real_", "NA_character_", "in")
_r_syntactic(s) = occursin(r"^((([A-Za-z]|[.][._A-Za-z])[._A-Za-z0-9]*)|[.])$", s) && !(s in _R_RESERVED)
_r_label(name) = _r_syntactic(name) ? name : "`" * name * "`"

# sum := product (('+' | '-') product)*
function _mm_sum!(p::_MMParser)
    terms, int = _mm_product!(p)
    while _peek(p) in ("+", "-")
        op = _take!(p)
        t2, i2 = _mm_product!(p)
        if op == "+"
            append!(terms, t2)
            i2 === nothing || (int = i2)
        else
            for t in t2
                filter!(!=(t), terms)
            end
            # removing the intercept: - 1 (or - 0 adding it back)
            i2 === true && (int = false)
            i2 === false && (int = true)
        end
    end
    return terms, int
end

# product := interaction ('*' interaction)*: a*b = a + b + a:b
function _mm_product!(p::_MMParser)
    terms, int = _mm_interaction!(p)
    while _peek(p) == "*"
        _take!(p)
        t2, _ = _mm_interaction!(p)
        terms = vcat(terms, t2, [sort(unique(vcat(a, b))) for a in terms for b in t2])
        int = nothing
    end
    return terms, int
end

# interaction := atom (':' atom)*
function _mm_interaction!(p::_MMParser)
    terms, int = _mm_atom!(p)
    while _peek(p) == ":"
        _take!(p)
        t2, _ = _mm_atom!(p)
        terms = [sort(unique(vcat(a, b))) for a in terms for b in t2]
        int = nothing
    end
    return terms, int
end

# atom := name | `name` | factor(name) | 0 | 1 | '(' sum ')'
# The intercept flag is true for 1, false for 0 (to be read by the caller)
function _mm_atom!(p::_MMParser)
    tok = _take!(p)
    tok == "" && throw(ArgumentError("model_matrix: the formula ends too early"))
    if tok == "("
        terms, int = _mm_sum!(p)
        _take!(p, ")")
        return terms, int
    elseif tok == "1"
        return Vector{Int}[], true
    elseif tok == "0"
        return Vector{Int}[], false
    elseif tok in ("factor", "as.factor") && _peek(p) == "("
        _take!(p, "(")
        name = _unquote_name(_take!(p))
        _take!(p, ")")
        return [[_mm_var!(p, "$tok($(_r_label(name)))", name, true)]], nothing
    elseif all(c -> isdigit(c) || c == '.', tok)
        throw(ArgumentError("model_matrix: number $tok in formula (only 0 and 1 are allowed)"))
    else
        name = _unquote_name(tok)
        return [[_mm_var!(p, _r_label(name), name, false)]], nothing
    end
end

# Levels and kind of a variable: (levels, labels) for a factor, nothing for numeric
function _mm_levels(v::_MMVar, x::AbstractVector)
    any(ismissing, x) && throw(ArgumentError("model_matrix: column $(v.column) has missing values"))
    if x isa CategoricalArray
        isordered(x) && throw(ArgumentError("model_matrix: $(v.column) is an ordered factor; R would use " *
                                            "polynomial contrasts, which are not supported"))
        levs = levels(x)
        return (levs, string.(levs))
    elseif eltype(x) <: Bool
        return ([false, true], ["FALSE", "TRUE"])
    elseif eltype(x) <: Real && !v.asfactor
        return nothing
    elseif eltype(x) <: Real
        levs = sort(unique(x))
        return (levs, [rnum(l) for l in levs])
    else
        levs = sort(unique(string.(x)))
        return (levs, levs)
    end
end

"""
    model_matrix(formula, data)

R's `model.matrix(formula, data)`: the design matrix of a model formula,
given as a string, for the columns of `data` (a `DataFrame` or any table),
as a `DataFrame` whose column names are R's. Use it as the `design` of
[`glmQLFit`](@ref), [`estimateDisp`](@ref) and the other functions.

```julia
design = model_matrix("~ batch + group", samples)
```

Supported: `+`, `-`, `*`, `:`, parentheses, `0`/`1`/`- 1` for the
intercept, backquoted names and `factor(x)`. Strings, booleans and
(unordered) categorical vectors are factors, numbers are covariates. Factors
get R's default treatment contrasts: with an intercept, one indicator per
level after the first; each term's factors are coded by contrasts or by
indicators by R's rule, so `~ 0 + group`, nested terms (`~ group +
group:batch`) and interactions give R's columns, in R's order. Levels are
those of a categorical vector, or the sorted values (by character code,
where R sorts strings in the session's locale). Not supported: ordered
factors (R's polynomial contrasts), `^`, `.`, functions other than
`factor`.
"""
function model_matrix(formula::AbstractString, data)
    df = DataFrame(data; copycols=false)
    n = nrow(df)
    parts = split(formula, '~')
    length(parts) == 2 || throw(ArgumentError("model_matrix: a formula needs one `~`"))
    p = _MMParser(_mm_tokens(parts[2]), 1, _MMVar[])
    isempty(p.toks) && throw(ArgumentError("model_matrix: the formula has no right-hand side"))
    terms, int = _mm_sum!(p)
    p.pos <= length(p.toks) && throw(ArgumentError("model_matrix: unexpected `$(_peek(p))` in formula"))
    intercept = int !== false

    # terms.formula: drop the intercept-only and duplicate terms, then sort by
    # order (stable)
    terms = unique(filter(!isempty, terms))
    terms = terms[sortperm(length.(terms); alg=MergeSort)]

    vars = p.vars
    for v in vars
        hasproperty(df, v.column) || throw(ArgumentError("model_matrix: no column $(v.column) in the data"))
    end
    cols = [df[!, v.column] for v in vars]
    levs = [_mm_levels(v, x) for (v, x) in zip(vars, cols)]
    isfactor = [l !== nothing for l in levs]
    for (v, l) in zip(vars, levs)
        l !== nothing && length(l[1]) < 2 &&
            throw(ArgumentError("model_matrix: contrasts can be applied only to factors with 2 or more levels ($(v.label))"))
    end

    # TermCode: a factor in a term is coded by contrasts if the term without
    # it is empty or contained in a preceding term, by indicators otherwise
    code = [Dict{Int,Int}() for _ in terms]
    for (j, t) in enumerate(terms), v in t
        rest = setdiff(t, [v])
        code[j][v] = (isempty(rest) || any(k -> issubset(rest, terms[k]), 1:j-1)) ? 1 : 2
    end
    # No intercept: the first factor of the first term with one gets indicators
    if !intercept
        done = false
        for (j, t) in enumerate(terms)
            for v in t
                if isfactor[v]
                    code[j][v] = 2
                    done = true
                    break
                end
            end
            done && break
        end
    end

    out = DataFrame()
    intercept && (out[!, "(Intercept)"] = ones(n))
    for (j, t) in enumerate(terms)
        # columns of each variable, then their products with the first
        # variable varying fastest
        pieces = map(t) do v
            if !isfactor[v]
                [(vars[v].label, Float64.(cols[v]))]
            else
                lv, lab = levs[v]
                keep = code[j][v] == 1 ? (2:length(lv)) : (1:length(lv))
                x = cols[v] isa CategoricalArray ? cols[v] : (eltype(cols[v]) <: Real ? cols[v] : string.(cols[v]))
                [(vars[v].label * lab[k], Float64.(x .== lv[k])) for k in keep]
            end
        end
        combos = [(pieces[1][i][1], pieces[1][i][2]) for i in eachindex(pieces[1])]
        for q in pieces[2:end]
            combos = [(a[1] * ":" * b[1], a[2] .* b[2]) for b in q for a in combos]
        end
        for (name, x) in combos
            out[!, name] = x
        end
    end
    return out
end
