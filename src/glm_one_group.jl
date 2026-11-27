# Port of edgeR 5.0.0: R/mglmOneGroup.R and glm_one_group_vec /
# fit_one_group_mat in src/glm.c.
# Original authors: Gordon Smyth (R), Aaron Lun (C++), Lizhong Chen (C).
# mglmOneGroup created 18 Aug 2010, last modified 11 Jul 2024.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    glm_one_group(counts, offset, disp, weights, maxit, tol, beta) -> (beta, converged)

Fit the log mean of a negative binomial model with a single group for one
gene by Fisher scoring (edgeR's `glm_one_group_vec`). A `NaN` starting `beta`
means "start from the log of the weighted mean of count/library size", the
exact answer in the gamma limit. Genes with no positive counts return
`-1e8`, as edgeR does (a large finite value rather than `-Inf`).

If `maxit` iterations pass without convergence, the last iterate is returned
with `converged = false`; edgeR leaves the result undefined in that case.
"""
function glm_one_group(counts::AbstractVector{Float64}, offset::AbstractVector{Float64},
                       disp::AbstractVector{Float64}, weights::AbstractVector{Float64},
                       maxit::Integer, tol::Real, beta::Real)
    low_value = 1e-10
    nlib = length(counts)
    allzero = true
    cur_beta = Float64(beta)
    if isnan(cur_beta)
        cur_beta = 0.0
        totweight = 0.0
        for j in 1:nlib
            v = counts[j]
            if v > low_value
                cur_beta += v / exp(offset[j]) * weights[j]
                allzero = false
            end
            totweight += weights[j]
        end
        cur_beta = log(cur_beta / totweight)
    else
        for j in 1:nlib
            if counts[j] > low_value
                allzero = false
                break
            end
        end
    end
    allzero && return (-1e8, true)

    for _ in 1:maxit
        dl = 0.0
        info = 0.0
        for j in 1:nlib
            mu = exp(cur_beta + offset[j])
            denominator = 1 + mu * disp[j]
            dl += (counts[j] - mu) / denominator * weights[j]
            info += mu / denominator * weights[j]
        end
        step = dl / info
        cur_beta += step
        abs(step) < tol && return (cur_beta, true)
    end
    return (cur_beta, false)
end

"""
    mglmOneGroup(y; dispersion=0, offset=0, weights=nothing, coef_start=nothing,
                 maxit=50, tol=1e-10, verbose=false)

Fit a negative binomial GLM with a single group (intercept only) to each row
of the count matrix `y`, returning the fitted coefficient (log mean relative
to the offset) per gene. `dispersion` is a scalar, one value per gene or a
matrix; `offset` and `weights` are a scalar, one value per sample or a matrix.
Rows with no positive counts get `-1e8`. With `verbose = true`, warns about
genes that did not converge.
"""
function mglmOneGroup(y::AbstractMatrix{<:Real}; dispersion=0, offset=0, weights=nothing,
                      coef_start=nothing, maxit::Integer=50, tol::Real=1e-10, verbose::Bool=false)
    check_counts(y)
    nr, nc = size(y)
    disp = compress_dispersions(y, dispersion)
    offsets = compress_offsets(y; offset)
    w = compress_weights(y, weights)
    start = coef_start === nothing ? fill(NaN, nr) :
            coef_start isa Real ? fill(Float64(coef_start), nr) : Vector{Float64}(coef_start)
    length(start) == nr || throw(DimensionMismatch("length(coef_start) must match nrow(y)"))

    coef = Vector{Float64}(undef, nr)
    conv = Vector{Bool}(undef, nr)
    foreach_chunk(nr) do rows
        yptr, optr, dptr, wptr = (Vector{Float64}(undef, nc) for _ in 1:4)
        for i in rows
            getrow!(yptr, y, i)
            getrow!(optr, offsets, i)
            getrow!(dptr, disp, i)
            getrow!(wptr, w, i)
            coef[i], conv[i] = glm_one_group(yptr, optr, dptr, wptr, maxit, tol, start[i])
        end
    end
    nfail = count(!, conv)
    verbose && nfail > 0 && @warn "max iterations exceeded for $nfail tags"
    return coef
end
