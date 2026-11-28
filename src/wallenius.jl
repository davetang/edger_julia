# SPDX-License-Identifier: GPL-2.0-or-later
#
# The trend correction of goana and kegga: limma 4.0.0's goanaTrend
# (R/goanaTrend.R) and tricubeMovingAverage (R/tricubeMovingAverage.R),
# and Wallenius' noncentral hypergeometric distribution, which limma takes
# from the BiasedUrn package (Agner Fog). Here it is computed from Fog's
# integral form (Fog 2008, Communications in Statistics, Simulation and
# Computation 37, 258-273).

"""
    tricubeMovingAverage(x; span=0.5, power=3)

limma's `tricubeMovingAverage`: a moving average of the series `x` with
tricube weights over a window of `span` times its length (rounded to an odd
number), rescaled at the ends.
"""
function tricubeMovingAverage(x::AbstractVector{<:Real}; span::Real=0.5, power::Real=3)
    x = Float64.(collect(x))
    span > 1 && (span = 1.0)
    span <= 0 && return x
    power < 0 && (power = 0)
    n = length(x)
    hwidth = floor(Int, span * n / 2)
    width = 2hwidth + 1
    if width > n
        width -= 2
        hwidth -= 1
    end
    hwidth <= 0 && return x
    u = rseq(-1, 1, width) .* (width / (width + 1))
    w = (1 .- abs.(u) .^ 3) .^ power
    w ./= rsum(w)
    xx = [zeros(hwidth); x; zeros(hwidth)]
    out = zeros(n)
    for k in 1:n                                 # stats::filter(sides = 2), in its order
        z = 0.0
        for j in 1:width
            z += w[j] * xx[k+2hwidth-(j-1)]
        end
        out[k] = z
    end
    cw = cumsum(w)
    out[1:hwidth] ./= cw[width-hwidth:width-1]
    out[n-hwidth+1:n] ./= cw[width-1:-1:width-hwidth]
    return out
end

"""
    goanaTrend(index_de, covariate; n_prior=10)

limma's `goanaTrend`: the probability that each gene is DE as a smooth
function of `covariate` (gene length or abundance, say): a tricube moving
average of the DE indicator over the genes in covariate order, shrunk
towards the overall DE proportion with `n_prior` prior genes. `index_de`
gives the DE genes (indices or a `Bool` vector).
"""
function goanaTrend(index_de, covariate::AbstractVector; n_prior::Real=10)
    ngenes = length(covariate)
    ngenes == 0 && return Float64[]
    isDE = zeros(ngenes)
    isDE[index_de] .= 1
    nDE = rsum(isDE)
    pmean = max(nDE / ngenes, 1e-5)
    p = zeros(ngenes)
    cov = [ismissing(v) ? NaN : Float64(v) for v in covariate]
    if any(isnan, cov)
        isna = isnan.(cov)
        p[isna] .= pmean
        p[.!isna] = goanaTrend(Bool.(isDE[.!isna]), cov[.!isna]; n_prior)
        return p
    end
    o = r_order(cov)
    # approx(c(20, 200), c(1, 0.5), xout = nDE, rule = 2)
    span = nDE <= 20 ? 1.0 : nDE >= 200 ? 0.5 : 1 + (nDE - 20) * (0.5 - 1) / (200 - 20)
    po = tricubeMovingAverage(isDE[o]; span)
    p[o] = (pmean * n_prior .+ po .* nDE) ./ (n_prior + nDE)
    return p
end

# ---------------------------------------------------------------------------
# Wallenius' noncentral hypergeometric distribution: x red balls among n
# drawn one at a time from m1 red and m2 black, each red one `odds` times
# as likely to be drawn as a black one. With t = exp(-d s), Fog's integral
#   P(x) = C(m1, x) C(m2, n - x) d ∫_0^∞ (1 - e^{-odds s})^x (1 - e^{-s})^(n-x) e^{-d s} ds,
# d = odds (m1 - x) + m2 - (n - x), has a log-concave integrand: it is
# integrated with Gauss-Legendre panels outward from its peak.

const _GL10 = let
    E = eigen(SymTridiagonal(zeros(10), [k / sqrt(4k^2 - 1) for k in 1:9]))
    (nodes=E.values, weights=2 .* E.vectors[1, :] .^ 2)
end

_log1mexp_neg(u) = u < log(2) ? log(-expm1(-u)) : log1p(-exp(-u))   # log(1 - e^-u), u > 0
_lchoose(m, k) = -log1p(m) - logbeta(m - k + 1, k + 1)     # less cancellation than loggammas
_logaddexp(a, b) = a == -Inf ? b : b == -Inf ? a : max(a, b) + log1p(exp(-abs(a - b)))

function _wnc_logpmf(x::Integer, m1::Integer, m2::Integer, n::Integer, odds::Real)
    lo, hi = max(0, n - m2), min(n, m1)
    (x < lo || x > hi) && return -Inf
    n == 0 && return 0.0
    isinf(odds) && return x == hi ? 0.0 : -Inf
    odds == 0 && return x == lo ? 0.0 : -Inf
    a, b = Float64(x), Float64(n - x)
    d = odds * (m1 - x) + (m2 - b)
    d <= 0 && return 0.0                              # every ball drawn
    f(s) = (a > 0 ? a * _log1mexp_neg(odds * s) : 0.0) + (b > 0 ? b * _log1mexp_neg(s) : 0.0) - d * s
    fp(s) = (a > 0 ? a * odds / expm1(odds * s) : 0.0) + (b > 0 ? b / expm1(s) : 0.0) - d
    fpp(s) = -(a > 0 ? a * odds^2 * 0.25 / sinh(odds * s / 2)^2 : 0.0) - (b > 0 ? b * 0.25 / sinh(s / 2)^2 : 0.0)

    # The peak: f' decreases from +Inf to -d; bracketed Newton
    hs = 1.0
    while fp(hs) > 0
        hs *= 2
    end
    ls = hs / 2
    while fp(ls) < 0 && ls > 1e-300
        ls /= 2
    end
    s0 = (ls + hs) / 2
    for _ in 1:300
        g = fp(s0)
        g > 0 ? (ls = s0) : (hs = s0)
        sn = s0 - g / fpp(s0)
        s0 = ls < sn < hs ? sn : (ls + hs) / 2
        hs - ls <= 4eps(s0) && break
    end
    fmax = f(s0)
    sigma = 1 / sqrt(-fpp(s0))
    function panel(l, r)
        h = (r - l) / 2
        m = (r + l) / 2
        return h * sum(_GL10.weights[k] * exp(f(m + h * _GL10.nodes[k]) - fmax) for k in 1:10)
    end
    total = 0.0
    l, w = s0, sigma                                  # right of the peak, widening
    while true
        c = panel(l, l + w)
        total += c
        c < 1e-17 * total && break
        l += w
        w *= 1.25
    end
    r, w = s0, sigma                                  # left of the peak, down to 0
    while r > 0
        l = max(r - w, 0.0)
        c = panel(l, r)
        total += c
        c < 1e-17 * total && break
        r = l
        w *= 1.25
    end
    return _lchoose(m1, a) + _lchoose(m2, b) + log(d) + fmax + log(total)
end

# P(X >= x) for Wallenius' distribution (limma's pWNCHypergeo(lower.tail =
# FALSE) + dWNCHypergeo). The distribution is unimodal: sum the tail that
# falls away from x.
function _wnc_upper(x::Integer, m1::Integer, m2::Integer, n::Integer, odds::Real)
    lo, hi = max(0, n - m2), min(n, m1)
    x <= lo && return 1.0
    x > hi && return 0.0
    lp(k) = _wnc_logpmf(k, m1, m2, n, odds)
    lx = lp(x)
    if lp(x - 1) < lx
        # x is below the mode: 1 - P(X < x)
        acc = -Inf
        for k in x-1:-1:lo
            t = lp(k)
            acc = _logaddexp(acc, t)
            t < acc + log(1e-17) && break
        end
        return max(-expm1(acc), 0.0)
    end
    acc = -Inf
    for k in x:hi
        t = k == x ? lx : lp(k)
        acc = _logaddexp(acc, t)
        t < acc + log(1e-17) && break
    end
    return min(exp(acc), 1.0)
end
