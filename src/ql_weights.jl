# Port of edgeR 5.0.0 src/ql_weights.c (negative binomial part): Chebyshev
# approximations to the bias ("alpha") and variance ("kappa") weights of the
# unit deviances, used by glmQLFit to adjust deviances and residual degrees
# of freedom. Original authors: Lizhong Chen and Gordon Smyth.
#
# The arithmetic follows the C code operation by operation; indices into the
# coefficient tables are written 0-based, as in C, and shifted by one.
#
# SPDX-License-Identifier: GPL-2.0-or-later

include("ql_weights_tables.jl")

const _QLW_LOW_BOUND = 1e-32

# Chebyshev series in z with n terms starting at (0-based) offset k of t:
# t[k] + t[k+1] z + sum_{i>=2} t[k+i] T_i(z), accumulated as in the C loops
@inline function _cheb1(t::Vector{Float64}, k::Int, z::Float64, n::Int)
    c0, c1 = 1.0, z
    out = t[k+1] + t[k+2] * z
    for i in 2:n-1
        c2 = 2 * z * c1 - c0
        out += t[k+i+1] * c2
        c0, c1 = c1, c2
    end
    return out
end

# T_0(z), ..., T_{N-1}(z) by the recurrence, as a tuple
@inline function _chebs(z::Float64, ::Val{N}) where {N}
    t = ntuple(_ -> 0.0, Val(N))
    t = Base.setindex(t, 1.0, 1)
    t = Base.setindex(t, z, 2)
    for i in 3:N
        t = Base.setindex(t, 2 * z * t[i-1] - t[i-2], i)
    end
    return t
end

# Two-dimensional series sum_i sum_j t[k] T_j(x) T_i(y), i outer, k advancing
@inline function _cheb2(t::Vector{Float64}, k::Int, x::Float64, y::Float64, n::Val{N}) where {N}
    xs = _chebs(x, n)
    ys = _chebs(y, n)
    out = 0.0
    for i in 1:N, j in 1:N
        out += t[k+1] * xs[j] * ys[i]
        k += 1
    end
    return out
end

function _pois_alpha(mu::Float64)
    mu < _QLW_LOW_BOUND && return 0.0
    logmu = 0.0
    if mu < 0.0200
        x = 2 * mu / 0.02 - 1
        logmu = log(mu)
        k = 0
    elseif mu < 0.4249
        x, k = (2 * mu - 0.4449) / 0.4049, 10
    elseif mu < 1.5000
        x, k = (2 * mu - 1.9249) / 1.0751, 20
    elseif mu < 3.5440
        x, k = (2 * mu - 5.0440) / 2.0440, 30
    elseif mu < 20.000
        x, k = (2 * mu - 23.544) / 16.456, 40
    else
        return 1 - 1 / (6 * mu) - 1 / (2 * mu * mu)
    end
    out = _cheb1(_QLW_POIS_ALPHA_WEIGHTS, k, x, 10)
    mu < 0.0200 && (out = -out * logmu / ((1 + logmu) * (1 + logmu)))
    return out
end

function _pois_kappa(mu::Float64)
    mu < _QLW_LOW_BOUND && return 0.0
    logmu = 0.0
    if mu < 0.0200
        x = 2 * mu / 0.02 - 1
        logmu = log(mu) / (1 + log(mu))
        k = 0
    elseif mu < 0.4966
        x, k = (2 * mu - 0.5166) / 0.4766, 10
    elseif mu < 1.5000
        x, k = (2 * mu - 1.9966) / 1.0034, 20
    elseif mu < 4.2714
        x, k = (2 * mu - 5.7714) / 2.7714, 30
    elseif mu < 20.000
        x, k = (2 * mu - 24.2714) / 15.7286, 40
    else
        return 1 - 1 / (2.5 * mu * mu)
    end
    out = _cheb1(_QLW_POIS_KAPPA_WEIGHTS, k, x, 10)
    mu < 0.0200 && (out = out * mu * logmu * logmu)
    return out
end

# Case 1: phi < 0.736
function _anbinomdevc_1(mu::Float64, phi::Float64)
    y = phi / 0.368 - 1
    mu < _QLW_LOW_BOUND && return 0.0
    if mu > 60
        k = mu > 120 ? 12 : mu > 80 ? 6 : 0
        out = _cheb1(_QLW_NB_A_1_3, k, y, 6)
        return out * (1 - 1 / (6 * mu) - 1 / (2 * mu * mu))
    elseif mu > 20
        x, k = mu < 25 ? ((2 * mu - 45) / 5, 0) : mu < 30 ? ((2 * mu - 55) / 5, 7) :
               mu < 40 ? ((mu - 35) / 5, 14) : ((mu - 50) / 10, 21)
        w1 = _cheb1(_QLW_NB_A_1_2, k, y, 7)
        w2 = _cheb1(_QLW_NB_A_1_2, k + 7, y, 7)
        w3 = _cheb1(_QLW_NB_A_1_2, k + 35, x, 7)
        return (w2 + (w1 - w2) * w3) * (1 - 1 / (6 * mu) - 1 / (2 * mu * mu))
    else
        x, k = mu < 0.01 ? (200 * mu - 1, 0) : mu < 0.33 ? ((2 * mu - 0.34) / 0.32, 49) :
               mu < 1.77 ? ((2 * mu - 2.10) / 1.44, 98) : mu < 4.00 ? ((2 * mu - 5.77) / 2.23, 147) :
               mu < 10.0 ? ((mu - 7) / 3, 196) : ((mu - 15) / 5, 245)
        return _cheb2(_QLW_NB_A_1_1, k, x, y, Val(7)) * _pois_alpha(mu)
    end
end

function _knbinomdevc_1(mu::Float64, phi::Float64)
    y = phi / 0.368 - 1
    mu < _QLW_LOW_BOUND && return 0.0
    if mu > 60
        k = mu > 250 ? 18 : mu > 120 ? 12 : mu > 80 ? 6 : 0
        out = _cheb1(_QLW_NB_K_1_3, k, y, 6)
        return out * (1 - 1 / (2.5 * mu * mu))
    elseif mu > 20
        x, k = mu < 25 ? ((2 * mu - 45) / 5, 0) : mu < 30 ? ((2 * mu - 55) / 5, 7) :
               mu < 40 ? ((mu - 35) / 5, 14) : ((mu - 50) / 10, 21)
        w1 = _cheb1(_QLW_NB_K_1_2, k, y, 7)
        w2 = _cheb1(_QLW_NB_K_1_2, k + 7, y, 7)
        w3 = _cheb1(_QLW_NB_K_1_2, k + 35, x, 7)
        return (w2 + (w1 - w2) * w3) * (1 - 1 / (2.5 * mu * mu))
    else
        x, k = mu < 0.01 ? (200 * mu - 1, 0) : mu < 0.33 ? ((2 * mu - 0.34) / 0.32, 49) :
               mu < 1.30 ? ((2 * mu - 1.63) / 0.97, 98) : mu < 4.00 ? ((2 * mu - 5.30) / 2.70, 147) :
               mu < 10.0 ? ((mu - 7) / 3, 196) : ((mu - 15) / 5, 245)
        return _cheb2(_QLW_NB_K_1_1, k, x, y, Val(7)) * _pois_kappa(mu)
    end
end

# Case 2: 0.736 <= phi <= 4
function _anbinomdevc_2(mu::Float64, phi::Float64)
    y = phi / 2 - 1
    mu < _QLW_LOW_BOUND && return 0.0
    if mu < 50
        x, k = mu < 0.01 ? (mu / 0.01 - 1, 0) : mu < 0.43 ? ((mu - 0.22) / 0.21, 100) :
               mu < 3.62 ? ((2 * mu - 4.05) / 3.19, 200) : mu < 10.0 ? ((2 * mu - 13.62) / 6.38, 300) :
               mu < 30.0 ? (mu / 10 - 2, 400) : (mu / 10 - 4, 500)
        out = _cheb2(_QLW_NB_A_2_1, k, x, y, Val(10))
        if mu < 0.01
            logmu = log(mu)
            out = out * (logmu / ((1 + logmu) * (1 + logmu)))
        end
        return out
    elseif mu < 5000
        x, k = mu < 100 ? (200 / mu - 3, 0) : mu < 1000 ? ((2000 / mu - 11) / 9, 10) : (2500 / mu - 1.5, 20)
        w1 = _cheb1(_QLW_NB_A_2_2, k, y, 10)
        w2 = _cheb1(_QLW_NB_A_2_2, k + 10, y, 10)
        w3 = _cheb1(_QLW_NB_A_2_2, k + 40, x, 10)
        return w1 + (w2 - w1) * w3
    else
        return _cheb1(_QLW_NB_A_2_2, 30, y, 10)
    end
end

function _knbinomdevc_2(mu::Float64, phi::Float64)
    y = phi / 2 - 1
    mu < _QLW_LOW_BOUND && return 0.0
    if mu < 50
        x, k = mu < 0.01 ? (mu / 0.01 - 1, 0) : mu < 0.50 ? ((2 * mu - 0.51) / 0.49, 100) :
               mu < 3.88 ? ((2 * mu - 4.38) / 3.38, 200) : mu < 10.0 ? ((2 * mu - 13.88) / 6.12, 300) :
               mu < 30.0 ? (mu / 10 - 2, 400) : (mu / 10 - 4, 500)
        out = _cheb2(_QLW_NB_K_2_1, k, x, y, Val(10))
        if mu < 0.01
            logmu = log(mu) / (1 + log(mu))
            out = out * mu * logmu * logmu
        end
        return out
    elseif mu < 5000
        x, k = mu < 100 ? (200 / mu - 3, 0) : mu < 1000 ? ((2000 / mu - 11) / 9, 10) : (2500 / mu - 1.5, 20)
        w1 = _cheb1(_QLW_NB_K_2_2, k, y, 10)
        w2 = _cheb1(_QLW_NB_K_2_2, k + 10, y, 10)
        w3 = _cheb1(_QLW_NB_K_2_2, k + 40, x, 10)
        return w1 + (w2 - w1) * w3
    else
        return _cheb1(_QLW_NB_K_2_2, 30, y, 10)
    end
end

"""
    compute_weight_negbin(u, phi, prior) -> (alpha, kappa)

edgeR's `compute_weight_negbin`: the deviance bias and variance weights for
a negative binomial mean `u / prior` and dispersion `phi` (capped at 4).
"""
function compute_weight_negbin(u::Float64, phi::Float64, prior::Float64)
    mu = u / prior
    if phi < 0.736
        return (_anbinomdevc_1(mu, phi), _knbinomdevc_1(mu, phi))
    else
        phi = min(phi, 4.000)
        return (_anbinomdevc_2(mu, phi), _knbinomdevc_2(mu, phi))
    end
end
