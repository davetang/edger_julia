# Port of edgeR 5.0.0: glmLRT in R/glmfit.R and aveLogCPM.DGEGLM in
# R/aveLogCPM.R.
# Original authors: Gordon Smyth, Davis McCarthy, Lizhong Chen and Yunshun
# Chen. glmLRT created 1 Jul 2010, last modified 5 May 2024.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""Upper tail of the chi-square distribution, R's `pchisq(x, df, lower.tail=FALSE)`."""
function pchisq_upper(x::Real, df::Real)
    isnan(x) && return NaN
    x <= 0 && return 1.0
    return gamma_inc(df / 2, x / 2)[2]
end

"""
    aveLogCPM(fit::DGEGLM; prior_count=2, dispersion=nothing)

Average log2-CPM of each gene from the counts, offsets, dispersions and
weights stored in a fit.
"""
function aveLogCPM(fit::DGEGLM; prior_count=2, dispersion=nothing)
    dispersion === nothing && (dispersion = fit.dispersion)
    return aveLogCPM(fit.counts; offset=fit.offset, prior_count, dispersion, weights=fit.weights)
end

"""
    DGELRT

Test results from [`glmLRT`](@ref), [`glmQLFTest`](@ref) and
[`glmTreat`](@ref): `table` (a DataFrame with `rownames`, `logFC`, `logCPM`,
then `LR` or `F`, and `PValue`), `comparison` (the coefficient or contrast
tested), `df_test`, `df_total` (QL tests), `lfc` (the fold-change threshold
of a TREAT test, if any), and the fit itself in `fit`. Fields of the fit can
be read directly too (`lrt.coefficients`), as in R.
"""
struct DGELRT
    fit::DGEGLM
    table::DataFrame
    comparison::Union{Nothing,String,Vector{String}}
    df_test::Union{Nothing,Float64,Vector{Float64}}
    df_total::Union{Nothing,Vector{Float64}}
    lfc::Union{Nothing,Float64,Vector{Float64}}
end
DGELRT(fit, table, comparison, df_test) = DGELRT(fit, table, comparison, df_test, nothing, nothing)

function Base.getproperty(x::DGELRT, s::Symbol)
    s in fieldnames(DGELRT) && return getfield(x, s)
    return getproperty(getfield(x, :fit), s)
end
Base.propertynames(x::DGELRT) = (fieldnames(DGELRT)..., fieldnames(DGEGLM)...)
Base.size(x::DGELRT) = size(getfield(x, :fit))
Base.show(io::IO, x::DGELRT) = print(io, "DGELRT(", nrow(x.table), " genes, comparison: ", comparison_label(x.comparison), ")")

comparison_label(c::Nothing) = ""
comparison_label(c::AbstractString) = c
comparison_label(c::AbstractVector) = join(c, " ")

"""
    glmLRT(glmfit::DGEGLM; coef=size(glmfit.design, 2), contrast=nothing)

Genewise likelihood ratio tests that one or more coefficients, or contrasts
of them, are zero. `coef` is an index, a vector of indices, or design column
name(s). A `contrast` (a vector, or a matrix with one column per contrast)
takes precedence: the design is reparametrized so the contrasts become
coefficients, exactly as edgeR does.

Returns a [`DGELRT`](@ref). With one coefficient the table has a `logFC`
column (log2 fold change); with several, one `logFC_<name>` column each,
named after the design columns, or after the columns of a `DataFrame`
contrast (numbered for a plain matrix).
"""
function glmLRT(glmfit::DGEGLM; coef=size(glmfit.design, 2), contrast=nothing)
    fit = copy(glmfit)
    fit.AveLogCPM === nothing && (fit.AveLogCPM = aveLogCPM(fit))
    fit.counts === nothing && throw(ArgumentError("glmfit has no counts"))
    nlibs = size(fit, 2)
    design = fit.design
    nbeta = size(design, 2)
    nbeta < 2 && throw(ArgumentError("Need at least two columns for design, usually the first is the intercept column"))
    coef_names = fit.coef_names

    if contrast === nothing
        coef isa AbstractVector && length(coef) > 1 && (coef = unique(coef))
        if coef isa AbstractString || coef isa AbstractVector{<:AbstractString}
            wanted = coef isa AbstractString ? [String(coef)] : String.(coef)
            (coef_names !== nothing && all(in(coef_names), wanted)) ||
                throw(ArgumentError("One or more named coef arguments do not match a column of the design matrix."))
            idx = [findfirst(==(c), coef_names) for c in wanted]
        else
            idx = coef isa Integer ? [Int(coef)] : collect(Int, coef)
        end
        comparison = coef_names === nothing ? nothing :
                     length(idx) == 1 ? coef_names[only(idx)] : coef_names[idx]
        logFC = fit.coefficients[:, idx] ./ LN2
        lfc_names = coef_names === nothing ? string.(1:length(idx)) : coef_names[idx]
    else
        cnames = contrast isa DataFrame ? names(contrast) : nothing
        C = contrast isa AbstractVector ? reshape(Vector{Float64}(contrast), :, 1) : Matrix{Float64}(contrast)
        size(C, 1) == size(fit.coefficients, 2) ||
            throw(DimensionMismatch("contrast vector of wrong length, should be equal to number of coefficients in the linear model."))
        qrc = rqr(C)
        ncontrasts = qrc.rank
        ncontrasts == 0 && throw(ArgumentError("contrasts are all zero"))
        idx = collect(1:ncontrasts)
        logFC = (fit.coefficients * C) ./ LN2
        lfc_names = cnames === nothing ? string.(1:size(C, 2)) : cnames
        if ncontrasts > 1
            comparison = "LR test on $ncontrasts degrees of freedom"
        else
            c = vec(C)
            nz = findall(!=(0), c)
            # paste() treats missing names as "", so unnamed designs give "1* -1*"
            comparison = join(["$(rnum(c[k]))*$(coef_names === nothing ? "" : coef_names[k])" for k in nz], " ")
        end
        # Reparametrize so the contrasts are the first coefficients
        Dvec = ones(max(nlibs, nbeta))
        Dvec[idx] .= diag(qrc.qr)[idx]
        Q = qr_qy(qrc, diagm(Dvec[1:nbeta]))
        design = design * Q
    end
    single = size(logFC, 2) == 1

    # Fit the null model
    design0 = design[:, setdiff(1:nbeta, idx)]
    fit_null = glmFit(fit.counts; design=design0, offset=fit.offset, weights=fit.weights,
                      dispersion=fit.dispersion, prior_count=0)

    # Likelihood ratio statistic
    LR = fit_null.deviance .- fit.deviance
    df_test = fit_null.df_residual .- fit.df_residual
    pvalue = pchisq_upper.(LR, df_test)

    table = DataFrame(rownames=make_unique(fit.rownames))
    if single
        table.logFC = vec(logFC)
    else
        for k in axes(logFC, 2)
            table[!, column_label("logFC.$(lfc_names[k])")] = logFC[:, k]
        end
    end
    table.logCPM = fit.AveLogCPM
    table.LR = LR
    table.PValue = pvalue
    fit.counts = nothing
    return DGELRT(fit, table, comparison, df_test)
end
