# Port of edgeR 5.0.0: R/nbinomDeviance.R and src/compute_nbdev.c.
# Original authors: Gordon Smyth (R), Aaron Lun (C++), Lizhong Chen (C).
# nbinomDeviance last modified 10 May 2024.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    unit_nb_deviance(y, mu, phi)

Negative binomial unit deviance for one observation (edgeR's
`compute_unit_nb_deviance`), switching to a Poisson expansion when the
dispersion is tiny and to the gamma limit when `mu * phi` is huge, so the
transitions stay smooth and stable.
"""
function unit_nb_deviance(y::Float64, mu::Float64, phi::Float64)
    # Protect against zero during division and logging
    y += 1e-8
    mu += 1e-8
    out = if phi < 1e-4
        resid = y - mu
        2 * (y * log(y / mu) - resid - 0.5 * resid * resid * phi * (1 + phi * (2.0 / 3.0 * resid - y)))
    else
        product = mu * phi
        if product > 1e6
            2 * ((y - mu) / mu - log(y / mu)) * mu / (1 + product)
        else
            invphi = 1 / phi
            2 * (y * log(y / mu) + (y + invphi) * log((mu + invphi) / (y + invphi)))
        end
    end
    return max(out, 0.0)
end

"""Weighted sum of unit deviances over one gene's libraries (edgeR's `nb_deviance_sum`)."""
function nb_deviance_sum(y, mu, disp, w)
    n = length(y)
    length(mu) == length(disp) == length(w) == n || throw(DimensionMismatch("nb_deviance_sum"))
    s = 0.0
    @inbounds for i in 1:n
        s += w[i] * unit_nb_deviance(Float64(y[i]), Float64(mu[i]), Float64(disp[i]))
    end
    return s
end

# edgeR's .compute_nbdeviance argument handling: a vector y is one gene.
function _deviance_args(y, mean, dispersion, weights)
    if y isa AbstractVector
        n = length(y)
        mean isa AbstractMatrix && throw(ArgumentError("mean is a matrix but y is not"))
        dispersion isa AbstractMatrix && throw(ArgumentError("dispersion is a matrix but y is not"))
        y = reshape(y, 1, n)
        mean = mean isa Real ? fill(Float64(mean), 1, n) : reshape(mean, 1, n)
        dispersion = dispersion isa Real ? dispersion : reshape(dispersion, 1, n)
    end
    mean isa AbstractMatrix || throw(ArgumentError("y is a matrix but mean is not"))
    size(mean) == size(y) || throw(DimensionMismatch("mean should have same dimensions as y"))
    return y, mean, compress_dispersions(y, dispersion), compress_weights(y, weights)
end

"""
    nbinomDeviance(y, mean; dispersion=0, weights=nothing)

Residual deviance of a negative binomial fit for each gene (row of `y`).
A vector `y` is one gene, with `mean` and `dispersion` one value per sample.
"""
function nbinomDeviance(y::AbstractVecOrMat{<:Real}, mean; dispersion=0, weights=nothing)
    yy, mu, disp, w = _deviance_args(y, mean, dispersion, weights)
    out = Vector{Float64}(undef, size(yy, 1))
    for i in axes(yy, 1)
        d = 0.0
        for j in axes(yy, 2)
            d += unit_nb_deviance(Float64(yy[i, j]), Float64(mu[i, j]), disp[i, j]) * w[i, j]
        end
        out[i] = d
    end
    return out
end

"""
    nbinomUnitDeviance(y, mean; dispersion=0)

Negative binomial unit deviance for every observation, in the shape of `y`.
"""
function nbinomUnitDeviance(y::AbstractVecOrMat{<:Real}, mean; dispersion=0)
    yy, mu, disp, _ = _deviance_args(y, mean, dispersion, nothing)
    out = [unit_nb_deviance(Float64(yy[i, j]), Float64(mu[i, j]), disp[i, j]) for i in axes(yy, 1), j in axes(yy, 2)]
    return y isa AbstractVector ? vec(out) : out
end
