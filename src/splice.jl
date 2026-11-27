# Port of edgeR 5.0.0's differential splicing: R/diffSpliceDGE.R
# (diffSpliceDGE, topSpliceDGE), R/diffSplice.R (diffSplice.DGEGLM) with
# src/diffsplice.c, the row subsetting of R/subsetting.R ("[.DGEGLM"), and
# limma's topSplice.
# Original authors: Yunshun Chen, Lizhong Chen and Gordon Smyth.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# ---------------------------------------------------------------------------
# Row subsetting of a fit (edgeR's "[.DGEGLM"): per-gene components are
# subset, scalars kept

function _fit_rows(fit::DGEGLM, i::AbstractVector{<:Integer})
    i = collect(Int, i)
    f = copy(fit)
    n = length(i)
    nc = size(fit, 2)
    vec_rows(x) = x isa AbstractVector && length(x) > 1 ? x[i] : x
    mat_rows(x) = x === nothing ? nothing : x[i, :]
    f.coefficients = fit.coefficients[i, :]
    f.unshrunk_coefficients = mat_rows(fit.unshrunk_coefficients)
    f.fitted_values = fit.fitted_values[i, :]
    f.deviance = fit.deviance[i]
    f.iter = fit.iter[i]
    f.failed = fit.failed[i]
    f.counts = mat_rows(fit.counts)
    f.df_residual = fit.df_residual[i]
    off = fit.offset
    f.offset = off isa ExpandedMatrix && rowrepeated(off) ? ExpandedMatrix(off.data, n, nc) :
               expand(Matrix(off[i, :]), n, nc; byrow=true)
    f.dispersion = fit.dispersion isa AbstractMatrix ? fit.dispersion[i, :] : vec_rows(fit.dispersion)
    f.weights = fit.weights === nothing ? nothing : expand(Matrix(fit.weights[i, :]), n, nc; byrow=true)
    f.genes = fit.genes === nothing ? nothing : fit.genes[i, :]
    f.rownames = fit.rownames[i]
    for s in (:AveLogCPM, :df_residual_zeros, :df_residual_adj, :deviance_adj, :df_prior, :s2_post, :s2_prior)
        setfield!(f, s, vec_rows(getfield(fit, s)))
    end
    return f
end

# Gene and exon IDs, the exon annotation, and the order by gene (then exon)
function _splice_ids(fit::DGEGLM, geneid, exonid)
    exon_genes = fit.genes === nothing ? DataFrame(ExonID=1:size(fit, 1)) : copy(fit.genes)
    if geneid isa Union{AbstractString,Symbol}
        genecolname = String(geneid)
        geneid = exon_genes[!, genecolname]
    else
        exon_genes.GeneID = collect(geneid)
        genecolname = "GeneID"
    end
    exoncolname = nothing
    if exonid !== nothing
        if exonid isa Union{AbstractString,Symbol}
            exoncolname = String(exonid)
            exonid = exon_genes[!, exoncolname]
        else
            exon_genes.ExonID = collect(exonid)
            exoncolname = "ExonID"
        end
    end
    return exon_genes, collect(geneid), exonid === nothing ? nothing : collect(exonid), genecolname, exoncolname
end

# R's order(geneid) or order(geneid, exonid): stable, by sort order of values
function _splice_order(geneid, exonid)
    keys = exonid === nothing ? collect(zip(geneid)) : collect(zip(geneid, exonid))
    return sortperm(keys; alg=Base.Sort.DEFAULT_STABLE, lt=isless)
end

# Exon counts per gene in order of first appearance (rowsum(rep(1, n), id))
function _run_lengths(ids)
    out = Int[]
    for k in eachindex(ids)
        if k == 1 || ids[k] != ids[k-1]
            push!(out, 1)
        else
            out[end] += 1
        end
    end
    return out
end

# Sums of x within consecutive runs of the same id (rowsum, reorder = FALSE,
# for ids sorted by gene)
function _sum_runs(x::AbstractVector, nexons::Vector{Int})
    out = zeros(length(nexons))
    k = 0
    for (g, n) in enumerate(nexons), _ in 1:n
        k += 1
        out[g] += x[k]
    end
    return out
end

# The coefficient to test and its design, as diffSpliceDGE and diffSplice
# work them out
function _splice_coef(design::Matrix{Float64}, coef_names, coef, contrast)
    if contrast === nothing
        if coef isa AbstractVector
            length(coef) > 1 && @warn "coef is a vector, should be a single value. Using first value only."
            coef = first(coef)
        end
        if coef isa AbstractString
            (coef_names !== nothing && coef in coef_names) ||
                throw(ArgumentError("One or more named coef arguments do not match a column of the design matrix."))
            coef = findfirst(==(coef), coef_names)
        end
        return (coef=Int(coef), design=design, C=nothing,
                name=coef_names === nothing ? nothing : coef_names[coef])
    end
    C = contrast isa AbstractVector ? reshape(Vector{Float64}(contrast), :, 1) : Matrix{Float64}(contrast)
    if size(C, 2) > 1
        @warn "contrast is a matrix, should be a vector. Using first column only."
        C = C[:, 1:1]
    end
    reform = contrastAsCoef(design, C; first=true)
    # R names the reformed contrast column "C<pivot>"
    return (coef=1, design=reform.design, C=C, name="C$(reform.qr.pivot[1])")
end

# Gene-level annotation: the columns of the exon annotation that are
# constant within genes (diffSplice in limma)
function _gene_genes(exon_genes::DataFrame, nexons::Vector{Int})
    last = cumsum(nexons)
    first = last .- nexons .+ 1
    notfirst = setdiff(1:nrow(exon_genes), first)
    isgene = [all(begin
                      col = exon_genes[!, c]
                      seen = Set{Any}()
                      dup = falses(length(col))
                      for k in eachindex(col)
                          dup[k] = col[k] in seen
                          push!(seen, col[k])
                      end
                      dup[notfirst]
                  end) for c in names(exon_genes)]
    gg = exon_genes[last, names(exon_genes)[isgene]]
    gg.NExons = nexons
    return gg
end

# Gene-level Simes p-values from exon p-values sorted by gene
function _simes(p::Vector{Float64}, nexons::Vector{Int})
    out = zeros(length(nexons))
    k = 0
    for (g, n) in enumerate(nexons)
        pg = sort(p[k+1:k+n])
        out[g] = minimum(pg[r] * n / r for r in 1:n)
        k += n
    end
    return out
end

# ---------------------------------------------------------------------------
# diffSpliceDGE

"""
    DiffSpliceDGE

Results of [`diffSpliceDGE`](@ref), as edgeR's `DGELRT` from it: the exon
annotation `genes` and `coefficients` (log fold change of each exon relative
to its gene), exon-level `exon_df_test`, `exon_LR` or `exon_F` and
`exon_p_value`, gene-level `gene_df_test`, `gene_LR` or (`gene_F`,
`gene_df_prior`, `gene_df_residual`), `gene_p_value` and
`gene_Simes_p_value`, and `gene_genes` (gene annotation with `NExons`).
"""
struct DiffSpliceDGE
    comparison::Union{Nothing,String}
    design::Matrix{Float64}
    coefficients::Vector{Float64}
    genes::DataFrame
    genecolname::String
    exoncolname::Union{Nothing,String}
    exon_df_test::Vector{Float64}
    exon_LR::Union{Nothing,Vector{Float64}}
    exon_F::Union{Nothing,Vector{Float64}}
    exon_p_value::Vector{Float64}
    gene_df_test::Vector{Float64}
    gene_LR::Union{Nothing,Vector{Float64}}
    gene_df_prior::Union{Nothing,Float64,Vector{Float64}}
    gene_df_residual::Union{Nothing,Vector{Float64}}
    gene_F::Union{Nothing,Vector{Float64}}
    gene_p_value::Vector{Float64}
    gene_Simes_p_value::Vector{Float64}
    gene_genes::DataFrame
end

"""
    diffSpliceDGE(glmfit; coef=size(glmfit.design, 2), contrast=nothing, geneid, exonid=nothing,
                  prior_count=0.125, robust=nothing, verbose=true)

Test for differential exon usage (edgeR's `diffSpliceDGE`) from an
exon-level fit by [`glmFit`](@ref) (likelihood ratio tests) or
[`glmQLFit`](@ref) (F-tests). `geneid` (and optionally `exonid`) is a
column name of `glmfit.genes` or a vector with one value per exon. Each
exon's fold change is compared with that of its gene; genes are tested by
exon-level statistics summed within genes and by Simes' method. Returns a
[`DiffSpliceDGE`](@ref).
"""
function diffSpliceDGE(glmfit::DGEGLM; coef=size(glmfit.design, 2), contrast=nothing, geneid, exonid=nothing,
                       prior_count::Real=0.125, robust=nothing, verbose::Bool=true)
    isLRT = glmfit.df_prior === nothing
    robust === nothing && !isLRT && (robust = length(glmfit.df_prior) > 1)
    exon_genes, gid, eid, genecolname, exoncolname = _splice_ids(glmfit, geneid, exonid)
    o = _splice_order(gid, eid)
    gid = gid[o]
    exon_genes = exon_genes[o, :]
    fit = _fit_rows(glmfit, o)

    design = fit.design
    size(design, 2) < 2 && throw(ArgumentError("Need at least two columns for design, usually the first is the intercept column"))
    t = _splice_coef(design, fit.coef_names, coef, contrast)
    k = t.coef
    beta = t.C === nothing ? fit.coefficients[:, k] : vec(fit.coefficients * t.C)
    design = t.design
    design0 = design[:, setdiff(1:size(design, 2), k)]

    nexons_all = _run_lengths(gid)
    if verbose
        println("Total number of exons:  ", length(gid))
        println("Total number of genes:  ", length(nexons_all))
        println("Number of genes with 1 exon:  ", count(==(1), nexons_all))
        println("Mean number of exons in a gene:  ", round(Int, rmean(Float64.(nexons_all))))
        println("Max number of exons in a gene:  ", maximum(nexons_all))
    end
    gene_keep = nexons_all .> 1
    ngenes = count(gene_keep)
    ngenes == 0 && throw(ArgumentError("No genes with more than one exon"))
    exon_keep = reduce(vcat, [fill(gene_keep[g], nexons_all[g]) for g in eachindex(nexons_all)])
    gid = gid[exon_keep]
    exon_genes = exon_genes[exon_keep, :]
    beta = beta[exon_keep]
    nexons = nexons_all[gene_keep]
    g = reduce(vcat, [fill(j, nexons[j]) for j in 1:ngenes])
    fit = _fit_rows(fit, findall(exon_keep))

    # Gene-level fit and the offsets that fix each exon at its gene's change
    ngene_counts = zeros(ngenes, size(fit, 2))
    let r = 0
        for (j, n) in enumerate(nexons), _ in 1:n
            r += 1
            ngene_counts[j, :] .+= view(fit.counts, r, :)
        end
    end
    fit_gene = glmFit(ngene_counts; design, dispersion=0.05, offset=vec(fit.offset[1, :]), prior_count)
    betabar = fit_gene.coefficients[g, k]
    nex, nlib = size(fit)
    offset_new = [fit.offset[i, j] + betabar[i] * design[j, k] for i in 1:nex, j in 1:nlib]
    coefficients = beta .- betabar

    dispersion = fit.average_ql_dispersion === nothing ? fit.dispersion : fit.dispersion ./ fit.average_ql_dispersion
    fit0 = glmFit(fit.counts; design=design0, offset=offset_new, dispersion, weights=fit.weights)

    exon_LR = fit0.deviance .- fit.deviance
    gene_LR = _sum_runs(exon_LR, nexons)
    exon_df_test = fit0.df_residual .- fit.df_residual
    gene_df_test = _sum_runs(exon_df_test, nexons)

    if isLRT
        exon_p = rpchisq.(exon_LR, exon_df_test; lower_tail=false)
        gene_p = rpchisq.(gene_LR, gene_df_test; lower_tail=false)
        exon_F = gene_F = gene_df_prior = gene_df_residual = nothing
    else
        if fit.df_residual_adj !== nothing
            exon_df_residual, exon_deviance = fit.df_residual_adj, fit.deviance_adj
        else
            exon_df_residual, exon_deviance = fit.df_residual_zeros, fit.deviance
        end
        gene_df_residual = _sum_runs(exon_df_residual, nexons)
        gene_s2 = _sum_runs(exon_deviance, nexons) ./ gene_df_residual
        squeeze = squeezeVar(gene_s2, gene_df_residual; robust)
        gene_df_prior = squeeze.df_prior
        gene_df_total = min.(gene_df_residual .+ gene_df_prior, rsum(gene_df_residual))
        gene_s2_post = squeeze.var_post
        exon_F = exon_LR ./ exon_df_test ./ gene_s2_post[g]
        gene_F = gene_LR ./ gene_df_test ./ gene_s2_post
        exon_p = rpf.(exon_F, exon_df_test, gene_df_total[g]; lower_tail=false)
        gene_p = rpf.(gene_F, gene_df_test, gene_df_total; lower_tail=false)
        # Not more significant than a chi-square test, for legacy fits
        if fit.df_residual_zeros !== nothing
            for i in findall(gene_s2_post[g] .< 1)
                exon_p[i] = max(exon_p[i], rpchisq(exon_LR[i], exon_df_test[i]; lower_tail=false))
            end
        end
    end
    return DiffSpliceDGE(t.name, design, coefficients, exon_genes, genecolname, exoncolname, exon_df_test,
                         isLRT ? exon_LR : nothing, exon_F, exon_p, gene_df_test, isLRT ? gene_LR : nothing,
                         gene_df_prior, gene_df_residual, gene_F, gene_p, _simes(exon_p, nexons),
                         _gene_genes(exon_genes, nexons))
end

"""
    topSpliceDGE(lrt::DiffSpliceDGE; test="Simes", number=10, FDR=1)

The top genes or exons from [`diffSpliceDGE`](@ref) (edgeR's
`topSpliceDGE`): `test = "Simes"` or `"gene"` ranks genes, `"exon"` ranks
exons. Returns a DataFrame with the annotation, the statistic, `P_Value`
and `FDR` (Benjamini-Hochberg); `FDR < 1` keeps only rows below it.
"""
function topSpliceDGE(lrt::DiffSpliceDGE; test="Simes", number::Real=10, FDR::Real=1)
    test = String(test)
    test == "simes" && (test = "Simes")
    test in ("Simes", "gene", "exon") || throw(ArgumentError("test must be \"Simes\", \"gene\" or \"exon\""))
    if test == "exon"
        number = min(number, nrow(lrt.genes))
        P = lrt.exon_p_value
        BH = p_adjust(P; method="BH")
        FDR < 1 && (number = min(number, count(BH .< FDR)))
        o = r_order(P)[1:Int(number)]
        out = lrt.genes[o, :]
        out.logFC = lrt.coefficients[o]
        lrt.exon_F === nothing ? (out.exon_LR = lrt.exon_LR[o]) : (out.exon_F = lrt.exon_F[o])
    else
        number = min(number, nrow(lrt.gene_genes))
        P = test == "Simes" ? lrt.gene_Simes_p_value : lrt.gene_p_value
        BH = p_adjust(P; method="BH")
        FDR < 1 && (number = min(number, count(BH .< FDR)))
        o = r_order(P)[1:Int(number)]
        out = lrt.gene_genes[o, :]
        if test == "gene"
            lrt.gene_F === nothing ? (out.gene_LR = lrt.gene_LR[o]) : (out.gene_F = lrt.gene_F[o])
        end
    end
    out.P_Value = P[o]
    out.FDR = BH[o]
    return out
end

# ---------------------------------------------------------------------------
# diffSplice (edgeR >= 4.4): the C solver, fit_diff_splice_mat

# Fitted means of one gene's splice null model (splice_autofill)
function _splice_autofill!(mu, n, nsamples, q, xcoef, D, beta, offset)
    betabar = beta[1]
    for e in 0:n-1, s in 1:nsamples
        base = e * nsamples
        eta = offset[base+s] + betabar * xcoef[s]
        for j in 1:q
            eta += beta[1+e*q+j] * D[s, j]
        end
        mu[base+s] = exp(eta)
    end
    return mu
end

# Solve (XtWX + lambda I) db = dl for the arrowhead XtWX (splice_solve);
# returns false if not positive definite
function _splice_solve!(db, n, q, a, b, A, dl, lambda)
    schur = a + lambda
    rhs0 = dl[1]
    u = zeros(n * q)
    v = zeros(n * q)
    for e in 0:n-1
        be = view(b, e*q+1:e*q+q)
        ge = view(dl, 2+e*q:1+e*q+q)
        Ade = Matrix{Float64}(reshape(A[e*q*q+1:e*q*q+q*q], q, q))   # column-major, as C stores Ae[j*q+k]
        for j in 1:q
            Ade[j, j] += lambda
        end
        if q == 1
            Ade[1] <= 0 && return false
            u[e*q+1] = be[1] / Ade[1]
            v[e*q+1] = ge[1] / Ade[1]
        else
            _, info = LAPACK.potrf!('U', Ade)
            info != 0 && return false
            ue = Vector{Float64}(be)
            ve = Vector{Float64}(ge)
            LAPACK.potrs!('U', Ade, ue)
            LAPACK.potrs!('U', Ade, ve)
            u[e*q+1:e*q+q] = ue
            v[e*q+1:e*q+q] = ve
        end
        bu = 0.0
        bv = 0.0
        for j in 1:q
            bu += be[j] * u[e*q+j]
            bv += be[j] * v[e*q+j]
        end
        schur -= bu
        rhs0 -= bv
    end
    schur <= 0 && return false
    d0 = rhs0 / schur
    db[1] = d0
    for e in 0:n-1, j in 1:q
        db[1+e*q+j] = v[e*q+j] - d0 * u[e*q+j]
    end
    return true
end

# Levenberg IRLS for one gene's splice null model (fit_splice_leven_vec);
# updates obt and omu in place, returns the deviance
function _fit_splice_leven!(obt, omu, n, nsamples, q, xcoef, D, y, offset, disp, wt, maxit, tol)
    low_value = 1e-10
    one_millionth = 1e-6
    supremely_low_value = 1e-13
    ridiculously_low_value = 1e-100
    N = n * nsamples
    P = 1 + n * q
    ymax = 0.0
    for i in 1:N
        y[i] > ymax && (ymax = y[i])
    end
    if ymax < low_value
        obt[1:P] .= NaN
        omu[1:N] .= 0
        return NaN
    end
    _splice_autofill!(omu, n, nsamples, q, xcoef, D, obt, offset)
    dev = nb_deviance_sum(view(y, 1:N), view(omu, 1:N), view(disp, 1:N), view(wt, 1:N))
    zwpt = zeros(N); drvt = zeros(N); nmu = zeros(N)
    dl = zeros(P); db = zeros(P); nbt = zeros(P)
    b = zeros(n * q); A = zeros(n * q * q)
    max_info = -1.0
    lambda = 0.0
    iter = 0
    failed = false
    while (iter += 1) <= maxit
        for i in 1:N
            cur_mu = omu[i]
            denom = 1 + cur_mu * disp[i]
            zwpt[i] = cur_mu / denom * wt[i]
            drvt[i] = (y[i] - cur_mu) / denom * wt[i]
        end
        a = 0.0
        dl[1] = 0.0
        for e in 0:n-1
            fill!(view(b, e*q+1:e*q+q), 0.0)
            fill!(view(dl, 2+e*q:1+e*q+q), 0.0)
            fill!(view(A, e*q*q+1:e*q*q+q*q), 0.0)
            base = e * nsamples
            for s in 1:nsamples
                zw = zwpt[base+s]
                dr = drvt[base+s]
                xc = xcoef[s]
                a += zw * xc * xc
                dl[1] += dr * xc
                for j in 1:q
                    dj = D[s, j]
                    b[e*q+j] += zw * xc * dj
                    dl[1+e*q+j] += dr * dj
                    for k in 1:q
                        A[e*q*q+(j-1)*q+k] += zw * dj * D[s, k]
                    end
                end
            end
        end
        a > max_info && (max_info = a)
        for e in 0:n-1, j in 1:q
            d = A[e*q*q+(j-1)*q+j]
            d > max_info && (max_info = d)
        end
        if iter == 1
            lambda = max(max_info * one_millionth, supremely_low_value)
        end
        lev = 0
        low_dev = false
        while true
            lev += 1
            while !_splice_solve!(db, n, q, a, b, A, dl, lambda)
                lambda *= 10
                lambda <= 0 && (lambda = ridiculously_low_value)
            end
            for c in 1:P
                nbt[c] = obt[c] + db[c]
            end
            _splice_autofill!(nmu, n, nsamples, q, xcoef, D, nbt, offset)
            ndev = nb_deviance_sum(view(y, 1:N), nmu, view(disp, 1:N), view(wt, 1:N))
            ndev / ymax < supremely_low_value && (low_dev = true)
            if ndev <= dev || low_dev
                obt[1:P] .= nbt
                omu[1:N] .= nmu
                dev = ndev
                break
            end
            lambda *= 2
            lambda <= 0 && (lambda = ridiculously_low_value)
            if lambda / max_info > 1 / supremely_low_value
                failed = true
                break
            end
        end
        divergence = 0.0
        for c in 1:P
            divergence += dl[c] * db[c]
        end
        (failed || low_dev || divergence < tol) && break
        lev == 1 && (lambda /= 10)
    end
    return dev
end

"""
    fit_diff_splice(y, offsets, disp, weights, design, coef, gene_nexons, gene_firstexon, nexons_approx,
                    maxit, tol, coef_start, exon_dev)

edgeR's `fit_diff_splice_mat`: for each gene, the null model in which its
exons share the tested coefficient, by Levenberg IRLS on the arrowhead
normal equations; and for each exon the model leaving it free (exact
leave-one-out fits for genes with up to `nexons_approx` exons, otherwise
an approximation). Returns `(exon_LR, exon_coef, gene_LR)`.
"""
function fit_diff_splice(y::AbstractMatrix, offsets::AbstractMatrix, disp::AbstractMatrix, weights::AbstractMatrix,
                         design::Matrix{Float64}, coef::Int, gene_nexons::Vector{Int}, gene_firstexon::Vector{Int},
                         nexons_approx::Integer, maxit::Integer, tol::Real, coef_start::Matrix{Float64},
                         exon_dev::Vector{Float64})
    nexons = size(y, 1)
    nsamples = size(y, 2)
    ncoef = size(design, 2)
    q = ncoef - 1
    col_map = [j < coef ? j : j + 1 for j in 1:q]
    D = design[:, col_map]
    xcoef = design[:, coef]
    exon_LR = zeros(nexons)
    exon_coef = zeros(nexons)
    gene_LR = zeros(length(gene_nexons))
    maximum(gene_nexons) < 2 && return (exon_LR=exon_LR, exon_coef=exon_coef, gene_LR=gene_LR)
    for (g, n) in enumerate(gene_nexons)
        n < 2 && continue
        first = gene_firstexon[g]               # 1-based
        rows = first:first+n-1
        gene_alt_dev = 0.0
        for e in rows
            gene_alt_dev += exon_dev[e]
        end
        yv = zeros(n * nsamples); ov = similar(yv); dv = similar(yv); wv = similar(yv)
        for (e, r) in enumerate(rows), s in 1:nsamples
            yv[(e-1)*nsamples+s] = y[r, s]
            ov[(e-1)*nsamples+s] = offsets[r, s]
            dv[(e-1)*nsamples+s] = disp[r, s]
            wv[(e-1)*nsamples+s] = weights[r, s]
        end
        start = zeros(1 + n * q)
        b1 = 0.0
        for r in rows
            b1 += coef_start[r, coef]
        end
        start[1] = b1 / n
        for (e, r) in enumerate(rows), j in 1:q
            start[1+(e-1)*q+j] = coef_start[r, col_map[j]]
        end
        mu = zeros(n * nsamples)
        null_dev = _fit_splice_leven!(start, mu, n, nsamples, q, xcoef, D, yv, ov, dv, wv, maxit, tol)
        gene_LR[g] = null_dev - gene_alt_dev
        betabar = start[1]
        if n > nexons_approx
            for (e, r) in enumerate(rows)
                exon_null_dev = 0.0
                for s in 1:nsamples
                    k = (e - 1) * nsamples + s
                    exon_null_dev += wv[k] * unit_nb_deviance(yv[k], mu[k], dv[k])
                end
                exon_LR[r] = exon_null_dev - exon_dev[r]
                exon_coef[r] = coef_start[r, coef] - betabar
            end
        elseif n > 2
            nr = n - 1
            for k in 1:n
                keep = [e for e in 1:n if e != k]
                idx = reduce(vcat, [((e-1)*nsamples+1):(e*nsamples) for e in keep])
                yr, orr, dr, wr = yv[idx], ov[idx], dv[idx], wv[idx]
                sr = zeros(1 + nr * q)
                b1r = 0.0
                for e in keep
                    b1r += coef_start[rows[e], coef]
                end
                sr[1] = b1r / (n - 1)
                for (pos, e) in enumerate(keep), j in 1:q
                    sr[1+(pos-1)*q+j] = coef_start[rows[e], col_map[j]]
                end
                mur = zeros(nr * nsamples)
                null_dev_red = _fit_splice_leven!(sr, mur, nr, nsamples, q, xcoef, D, yr, orr, dr, wr, maxit, tol)
                exon_LR[rows[k]] = null_dev - (exon_dev[rows[k]] + null_dev_red)
                exon_coef[rows[k]] = coef_start[rows[k], coef] - sr[1]
            end
        else
            exon_LR[first] = gene_LR[g]
            exon_LR[first+1] = gene_LR[g]
            exon_coef[first] = coef_start[first, coef] - coef_start[first+1, coef]
            exon_coef[first+1] = coef_start[first+1, coef] - coef_start[first, coef]
        end
    end
    return (exon_LR=exon_LR, exon_coef=exon_coef, gene_LR=gene_LR)
end

"""
    DiffSplice

Results of [`diffSplice`](@ref) (edgeR's `MArrayLM` from `diffSplice`):
exon-level `genes`, `coefficients` (log fold change of each exon relative
to the rest of its gene), `t` and `p_value`; gene-level `gene_genes` (with
`NExons`), `gene_df_prior`, `gene_df_residual`, `gene_df_total`,
`gene_s2`, `gene_s2_prior`, `gene_s2_post`, `gene_F`, `gene_F_p_value`,
`gene_simes_p_value`, `gene_bonferroni_p_value`; and `gene_firstexon`,
`gene_lastexon`.
"""
struct DiffSplice
    comparison::Union{Nothing,String}
    design::Matrix{Float64}
    genes::DataFrame
    genecolname::String
    exoncolname::Union{Nothing,String}
    coefficients::Vector{Float64}
    nexons_approx::Int
    t::Vector{Float64}
    p_value::Vector{Float64}
    gene_df_prior::Union{Float64,Vector{Float64}}
    gene_df_residual::Vector{Float64}
    gene_df_total::Vector{Float64}
    gene_s2::Vector{Float64}
    gene_s2_prior::Union{Float64,Vector{Float64}}
    gene_s2_post::Vector{Float64}
    gene_F::Vector{Float64}
    gene_F_p_value::Vector{Float64}
    gene_genes::DataFrame
    gene_firstexon::Vector{Int}
    gene_lastexon::Vector{Int}
    gene_simes_p_value::Vector{Float64}
    gene_bonferroni_p_value::Vector{Float64}
end

"""
    diffSplice(fit::DGEGLM; coef=size(fit.design, 2), contrast=nothing, geneid, exonid=nothing,
               robust=nothing, nexons_approx=10, verbose=true)

Test for differential exon usage from an exon-level [`glmQLFit`](@ref) fit
(edgeR's `diffSplice` method for `DGEGLM`, edgeR >= 4.4). Each exon is
compared with the other exons of its gene by refitting the null model in
which they share the tested coefficient; genes with more than
`nexons_approx` exons use an approximation. Returns a
[`DiffSplice`](@ref); see [`topSplice`](@ref).
"""
function diffSplice(fit::DGEGLM; coef=size(fit.design, 2), contrast=nothing, geneid, exonid=nothing,
                    robust=nothing, nexons_approx::Integer=10, verbose::Bool=true)
    fit.s2_post === nothing && throw(ArgumentError("need to run glmQLFit before diffSplice"))
    robust === nothing && (robust = length(fit.df_prior) > 1)
    exon_genes, gid, eid, genecolname, exoncolname = _splice_ids(fit, geneid, exonid)
    if any(ismissing, gid)
        na = findall(ismissing, gid)
        gid = Any[gid...]
        gid[na] = ["NA$k" for k in eachindex(na)]
    end
    o = _splice_order(gid, eid)
    exon_genes = exon_genes[o, :]
    gid = gid[o]
    fit = _fit_rows(fit, o)
    design = fit.design
    size(design, 2) < 2 && throw(ArgumentError("Need at least two columns for design, usually the first is the intercept column"))
    t = _splice_coef(design, fit.coef_names, coef, contrast)
    k = t.coef
    design = t.design
    if t.C === nothing
        beta = fit.coefficients
    else
        refit = glmFit(fit.counts; design, dispersion=fit.dispersion, offset=fit.offset, weights=fit.weights)
        beta = refit.coefficients
    end

    nexons_all = _run_lengths(gid)
    if verbose
        println("Total number of exons:  ", length(gid))
        println("Total number of genes:  ", length(nexons_all))
        println("Number of genes with 1 exon:  ", count(==(1), nexons_all))
        println("Mean number of exons in a gene:  ", round(Int, rmean(Float64.(nexons_all))))
        println("Max number of exons in a gene:  ", maximum(nexons_all))
    end
    gene_keep = nexons_all .> 1
    ngenes = count(gene_keep)
    ngenes == 0 && throw(ArgumentError("No genes with more than one exon"))
    exon_keep = reduce(vcat, [fill(gene_keep[g], nexons_all[g]) for g in eachindex(nexons_all)])
    gid = gid[exon_keep]
    exon_genes = exon_genes[exon_keep, :]
    nexons = nexons_all[gene_keep]
    keep = findall(exon_keep)
    fit = _fit_rows(fit, keep)
    beta = beta[keep, :]

    y = fit.counts
    w = compress_weights(y, fit.weights)
    off = compress_offsets(y; offset=fit.offset)
    dispersion = fit.average_ql_dispersion === nothing ? fit.dispersion : fit.dispersion ./ fit.average_ql_dispersion
    disp = compress_dispersions(y, dispersion)
    lastexon = cumsum(nexons)
    firstexon = lastexon .- nexons .+ 1
    res = fit_diff_splice(y, off, disp, w, design, k, nexons, firstexon, nexons_approx, 250, 1e-6,
                          Matrix{Float64}(beta), fit.deviance)

    nex = length(gid)
    exon_df_test = ones(nex)
    gene_df_test = Float64.(nexons .- 1)
    if fit.average_ql_dispersion === nothing
        dfr, dev = fit.df_residual_zeros, fit.deviance
    else
        dfr, dev = fit.df_residual_adj, fit.deviance_adj
    end
    gene_df_residual = _sum_runs(dfr, nexons)
    gene_s2 = _sum_runs(dev, nexons) ./ gene_df_residual
    gene_AveLogCPM = _sum_runs(dfr .* fit.AveLogCPM, nexons) ./ gene_df_residual
    covariate = length(fit.s2_prior) > 1 ? gene_AveLogCPM : nothing
    squeeze = squeezeVar(gene_s2, gene_df_residual; covariate, robust)
    gene_df_total = min.(gene_df_residual .+ squeeze.df_prior, rsum(gene_df_residual))
    gene_s2_post = squeeze.var_post
    g = reduce(vcat, [fill(j, nexons[j]) for j in 1:ngenes])
    exon_F = res.exon_LR ./ exon_df_test ./ gene_s2_post[g]
    gene_F = res.gene_LR ./ gene_df_test ./ gene_s2_post
    exon_t = sqrt.(max.(0, exon_F)) .* sign.(res.exon_coef)
    exon_p = rpf.(exon_F, exon_df_test, gene_df_total[g]; lower_tail=false)
    gene_p = rpf.(gene_F, gene_df_test, gene_df_total; lower_tail=false)

    gg = _gene_genes(exon_genes, nexons)
    # Simes and Bonferroni from exon p-values sorted within genes
    simes = _simes(exon_p, nexons)
    bonf = [min(minimum(exon_p[firstexon[j]:lastexon[j]]) * (nexons[j] - 1), 1) for j in 1:ngenes]
    return DiffSplice(t.name, design, exon_genes, genecolname, exoncolname, res.exon_coef, Int(nexons_approx),
                      exon_t, exon_p, squeeze.df_prior, gene_df_residual, gene_df_total, gene_s2,
                      squeeze.var_prior, gene_s2_post, gene_F, gene_p, gg, firstexon, lastexon, simes, bonf)
end

"""
    topSplice(fit::DiffSplice; test="F", number=10, FDR=1, sort_by="p")

limma's `topSplice` for [`diffSplice`](@ref) results: `test = "F"` or
`"simes"` ranks genes, `"t"` ranks exons. Returns a DataFrame with the
annotation, the statistic, `P_Value` and `FDR`. `sort_by` is `"p"`,
`"none"`, `"logFC"` (exon test only) or `"NExons"` (gene tests only).
"""
function topSplice(fit::DiffSplice; test="F", number::Real=10, FDR::Real=1, sort_by="p")
    test = String(test)
    test == "f" && (test = "F")
    test in ("simes", "F", "t") || throw(ArgumentError("test must be \"simes\", \"F\" or \"t\""))
    sort_by = String(sort_by)
    sort_by in ("p", "none", "logFC", "NExons") || throw(ArgumentError("unknown sort_by"))
    sort_by == "logFC" && test != "t" && throw(ArgumentError("Sorting by logFC only available with Simes test"))
    sort_by == "NExons" && test == "t" && throw(ArgumentError("Sorting by NExons only available with gene-level tests"))
    if test == "t"
        out = copy(fit.genes)
        out.logFC = fit.coefficients
        out.t = fit.t
        out.P_Value = fit.p_value
    elseif test == "F"
        out = copy(fit.gene_genes)
        out.F = fit.gene_F
        out.P_Value = fit.gene_F_p_value
    else
        out = copy(fit.gene_genes)
        out.P_Value = fit.gene_simes_p_value
    end
    out.FDR = p_adjust(out.P_Value; method="BH")
    FDR < 1 && (out = out[out.FDR .<= FDR, :])
    number = min(number, nrow(out))
    number <= 1 && return out
    o = sort_by == "p" ? r_order(out.P_Value) :
        sort_by == "logFC" ? r_order(abs.(out.logFC); decreasing=true) :
        sort_by == "NExons" ? r_order(-Float64.(out.NExons), out.P_Value) :
        collect(1:nrow(out))
    return out[o[1:Int(number)], :]
end
