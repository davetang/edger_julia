# R's distribution functions and root finding, as needed by edgeR's
# quasi-likelihood tests and limma's robust variance moderation:
#
# - pnorm (Cody's algorithm, pnorm_both in pnorm.c), dnorm and qnorm
#   (Wichura's AS 241, qnorm.c): R's own algorithms, bit for bit
# - pf, pt, pchisq following R's nmath (pf.c, pt.c, pgamma), with
#   SpecialFunctions' incomplete beta and gamma (TOMS 708 and
#   DiDonato-Morris, as in R) doing the work, and continued fractions for
#   log tails below floatmin; the F density on the log scale
# - qf, qchisq via SpecialFunctions' inverses, checked against the forward
#   tail and corrected by root finding where they miss (R's qbeta and
#   qgamma are not ported): about 1e-13 from R
# - uniroot (R_zeroin2 in src/library/stats/src/zeroin.c)
#
# R is GPL (>= 2).
#
# SPDX-License-Identifier: GPL-2.0-or-later

# R_D__0, R_D__1 and friends
_d0(log_p) = log_p ? -Inf : 0.0
_d1(log_p) = log_p ? 0.0 : 1.0
_dt0(lower_tail, log_p) = lower_tail ? _d0(log_p) : _d1(log_p)
_dt1(lower_tail, log_p) = lower_tail ? _d1(log_p) : _d0(log_p)
_dval(p, log_p) = log_p ? log(p) : p

"""
    rpbeta(x, a, b; lower_tail=true, log_p=false)

R's `pbeta` for finite positive shape parameters (TOMS 708 `bratio`, called
with `1 - x` computed as R does). With `log_p = true`, a tail too small for
a double is computed on the log scale (as R's `bratio` does).
"""
function rpbeta(x::Real, a::Real, b::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(a) || isnan(b)) && return NaN
    x <= 0 && return _dt0(lower_tail, log_p)
    x >= 1 && return _dt1(lower_tail, log_p)
    return _pbeta_core(Float64(x), 0.5 - x + 0.5, Float64(a), Float64(b); lower_tail, log_p)
end

# I_x(a, b) given x and 1 - x separately (R's bratio(a, b, x, y, ...)), with
# far log tails on the log scale
function _pbeta_core(x::Float64, x1::Float64, a::Float64, b::Float64; lower_tail::Bool=true, log_p::Bool=false)
    w, wc = beta_inc(a, b, x, x1)
    v = lower_tail ? w : wc
    if log_p
        v > 0.5 && return log1p(-(lower_tail ? wc : w))
        v < 1e-280 && return lower_tail ? _log_beta_tail(x, x1, a, b) : _log_beta_tail(x1, x, b, a)
        return log(v)
    end
    return v
end

# log I_x(a, b) for a tail far below floatmin: x^a (1-x)^b / (a B(a, b)) times
# the continued fraction for I_x (modified Lentz), which converges quickly
# when x < (a + 1) / (a + b + 2), as it is in such a tail.
function _log_beta_tail(x::Float64, x1::Float64, a::Float64, b::Float64)
    tiny = 1e-300
    qab, qap, qam = a + b, a + 1, a - 1
    c = 1.0
    d = 1 - qab * x / qap
    abs(d) < tiny && (d = tiny)
    d = 1 / d
    h = d
    for m in 1:10_000
        m2 = 2m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1 + aa * d
        abs(d) < tiny && (d = tiny)
        c = 1 + aa / c
        abs(c) < tiny && (c = tiny)
        d = 1 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1 + aa * d
        abs(d) < tiny && (d = tiny)
        c = 1 + aa / c
        abs(c) < tiny && (c = tiny)
        d = 1 / d
        del = d * c
        h *= del
        abs(del - 1) < 1e-16 && break
    end
    # x and x1 = 1 - x: take the log of the larger through log1p of the smaller
    lx, lx1 = x <= 0.5 ? (log(x), log1p(-x)) : (log1p(-x1), log(x1))
    return a * lx + b * lx1 - log(a) - logbeta(a, b) + log(h)
end

"""
    rpchisq(x, df; lower_tail=true, log_p=false)

R's `pchisq`.
"""
function rpchisq(x::Real, df::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(df)) && return NaN
    df < 0 && return NaN
    x <= 0 && return _dt0(lower_tail, log_p)
    isinf(x) && return _dt1(lower_tail, log_p)
    df == 0 && return _dt1(lower_tail, log_p)
    p, q = gamma_inc(df / 2, x / 2)
    v = lower_tail ? p : q
    if log_p
        v > 0.5 && return log1p(-(lower_tail ? q : p))
        v < 1e-280 && return _log_gamma_tail(df / 2, x / 2, lower_tail)
        return log(v)
    end
    return v
end

# log P(a, x) or log Q(a, x) (regularized incomplete gamma) for a tail far
# below floatmin: the series for P, the Legendre continued fraction for Q.
function _log_gamma_tail(a::Float64, x::Float64, lower::Bool)
    if lower
        ap, del = a, 1 / a
        sum = del
        for _ in 1:100_000
            ap += 1
            del *= x / ap
            sum += del
            abs(del) < abs(sum) * eps(Float64) && break
        end
        return -x + a * log(x) - loggamma(a) + log(sum)
    end
    tiny = 1e-300
    b = x + 1 - a
    c = 1 / tiny
    d = 1 / b
    h = d
    for i in 1:100_000
        an = -i * (i - a)
        b += 2
        d = an * d + b
        abs(d) < tiny && (d = tiny)
        c = b + an / c
        abs(c) < tiny && (c = tiny)
        d = 1 / d
        del = d * c
        h *= del
        abs(del - 1) < eps(Float64) && break
    end
    return -x + a * log(x) - loggamma(a) + log(h)
end

"""
    rpf(x, df1, df2; lower_tail=true, log_p=false)

R's `pf`, including its choice of which incomplete beta to evaluate (the
one whose argument is not squeezed against 1) and its limits for infinite
degrees of freedom.
"""
function rpf(x::Real, df1::Real, df2::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(df1) || isnan(df2)) && return NaN
    (df1 <= 0 || df2 <= 0) && return NaN
    x <= 0 && return _dt0(lower_tail, log_p)
    isinf(x) && return _dt1(lower_tail, log_p)
    if isinf(df2)
        if isinf(df1)
            x < 1 && return _dt0(lower_tail, log_p)
            x == 1 && return log_p ? -log(2.0) : 0.5
            return _dt1(lower_tail, log_p)
        end
        return rpchisq(x * df1, df1; lower_tail, log_p)
    end
    isinf(df1) && return rpchisq(df2 / x, df2; lower_tail=!lower_tail, log_p)
    if df1 * x > df2
        return rpbeta(df2 / (df2 + df1 * x), df2 / 2, df1 / 2; lower_tail=!lower_tail, log_p)
    else
        return rpbeta(df1 * x / (df2 + df1 * x), df1 / 2, df2 / 2; lower_tail, log_p)
    end
end

"""
    rpt(x, n; lower_tail=true, log_p=false)

R's `pt` for finite degrees of freedom.
"""
function rpt(x::Real, n::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(n)) && return NaN
    n <= 0 && return NaN
    if isinf(x)
        return x < 0 ? _dt0(lower_tail, log_p) : _dt1(lower_tail, log_p)
    end
    isinf(n) && return rpnorm(x; lower_tail, log_p)
    nx = 1 + (x / n) * x
    if nx > 1e100
        lval = -0.5 * n * (2 * log(abs(x)) - log(n)) - logbeta(0.5 * n, 0.5) - log(0.5 * n)
        val = log_p ? lval : exp(lval)
    else
        val = n > x * x ? rpbeta(x * x / (n + x * x), 0.5, n / 2; lower_tail=false, log_p) :
                          rpbeta(1 / nx, n / 2, 0.5; lower_tail=true, log_p)
    end
    x <= 0 && (lower_tail = !lower_tail)
    if log_p
        return lower_tail ? log1p(-0.5 * exp(val)) : val - log(2.0)
    else
        val /= 2
        return lower_tail ? 0.5 - val + 0.5 : val
    end
end

const _PN_A = (2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582,
               18154.981253343561249, 0.065682337918207449113)
const _PN_B = (47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956)
const _PN_C = (0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979,
               597.27027639480026226, 2494.5375852903726711, 6848.1904505362823326,
               11602.651437647350124, 9842.7148383839780218, 1.0765576773720192317e-8)
const _PN_D = (22.266688044328115691, 235.38790178262499861, 1519.377599407554805,
               6485.558298266760755, 18615.571640885098091, 34900.952721145977266,
               38912.003286093271411, 19685.429676859990727)
const _PN_P = (0.21589853405795699, 0.1274011611602473639, 0.022235277870649807,
               0.001421619193227893466, 2.9112874951168792e-5, 0.02307344176494017303)
const _PN_Q = (1.28426009614491121, 0.468238212480865118, 0.0659881378689285515,
               0.00378239633202758244, 7.29751555083966205e-5)

"""
    rpnorm(x; mean=0, sd=1, lower_tail=true, log_p=false)

R's `pnorm` (`pnorm_both`, Cody's algorithm), for a normal with `mean` and
`sd`.
"""
function rpnorm(x0::Real; mean::Real=0.0, sd::Real=1.0, lower_tail::Bool=true, log_p::Bool=false)
    x = (Float64(x0) - mean) / sd
    isnan(x) && return NaN
    isinf(x) && return x < 0 ? _dt0(lower_tail, log_p) : _dt1(lower_tail, log_p)
    lower, upper = lower_tail, !lower_tail
    cum = ccum = 0.0
    y = abs(x)
    do_del(X, temp) = _pnorm_do_del(X, temp, x, log_p, lower, upper)
    if y <= 0.67448975
        if y > eps(Float64) * 0.5
            xsq = x * x
            xnum = _PN_A[5] * xsq
            xden = xsq
            for i in 1:3
                xnum = (xnum + _PN_A[i]) * xsq
                xden = (xden + _PN_B[i]) * xsq
            end
        else
            xnum = xden = 0.0
        end
        temp = x * (xnum + _PN_A[4]) / (xden + _PN_B[4])
        cum, ccum = 0.5 + temp, 0.5 - temp
        if log_p
            cum, ccum = log(cum), log(ccum)
        end
    elseif y <= sqrt(32.0)
        xnum = _PN_C[9] * y
        xden = y
        for i in 1:7
            xnum = (xnum + _PN_C[i]) * y
            xden = (xden + _PN_D[i]) * y
        end
        temp = (xnum + _PN_C[8]) / (xden + _PN_D[8])
        cum, ccum = do_del(y, temp)
    elseif (log_p && y < 1e170) || (lower && -37.5193 < x < 8.2924) || (upper && -8.2924 < x < 37.5193)
        xsq = 1.0 / (x * x)
        xnum = _PN_P[6] * xsq
        xden = xsq
        for i in 1:4
            xnum = (xnum + _PN_P[i]) * xsq
            xden = (xden + _PN_Q[i]) * xsq
        end
        temp = xsq * (xnum + _PN_P[5]) / (xden + _PN_Q[5])
        temp = (_M_1_SQRT_2PI - temp) / y
        cum, ccum = do_del(x, temp)
    else
        cum, ccum = x > 0 ? (_d1(log_p), _d0(log_p)) : (_d0(log_p), _d1(log_p))
    end
    return lower_tail ? cum : ccum
end

const _M_1_SQRT_2PI = 0.398942280401432677939946059934

# R's do_del in pnorm_both: exp(-X^2/2) times temp, with X^2 split for
# accuracy, for the tail of x
function _pnorm_do_del(X::Float64, temp::Float64, x::Float64, log_p::Bool, lower::Bool, upper::Bool)
    xsq = trunc(X * 16) / 16
    del = (X - xsq) * (X + xsq)
    if log_p
        c = (-xsq * ldexp(xsq, -1)) - ldexp(del, -1) + log(temp)
        cc = ((lower && x > 0) || (upper && x <= 0)) ?
             log1p(-exp(-xsq * ldexp(xsq, -1)) * exp(-ldexp(del, -1)) * temp) : 0.0
    else
        c = exp(-xsq * ldexp(xsq, -1)) * exp(-ldexp(del, -1)) * temp
        cc = 1.0 - c
    end
    x > 0 && ((c, cc) = (cc, c))      # swap_tail
    return c, cc
end

"""
    rdnorm(x)

R's `dnorm` (standard normal density), splitting `x` for accuracy in the
tails as R does.
"""
function rdnorm(x::Real)
    isnan(x) && return NaN
    x = abs(x)
    x >= 2 * sqrt(floatmax(Float64)) && return 0.0
    x < 5 && return _M_1_SQRT_2PI * exp(-0.5 * x * x)
    x > sqrt(-2 * log(2.0) * (-1021 + 1 - 53)) && return 0.0
    x1 = ldexp(round(ldexp(x, 16)), -16)
    x2 = x - x1
    return _M_1_SQRT_2PI * (exp(-0.5 * x1 * x1) * exp((-0.5 * x2 - x1) * x2))
end

"""
    rdf(x, m, n)

Density of the F distribution with `m` and `n` degrees of freedom (`n` may
be infinite), computed on the log scale.
"""
function rdf(x::Real, m::Real, n::Real)
    (isnan(x) || isnan(m) || isnan(n)) && return NaN
    (m <= 0 || n <= 0) && return NaN
    x < 0 && return 0.0
    x == 0 && return m > 2 ? 0.0 : (m == 2 ? 1.0 : Inf)
    if isinf(n)
        isinf(m) && return x == 1 ? Inf : 0.0
        # dgamma(x, shape = m/2, scale = 2/m)
        k = m / 2
        return exp(k * log(k) + (k - 1) * log(x) - k * x - loggamma(k))
    end
    lf = (m / 2) * log(m / n) + (m / 2 - 1) * log(x) - ((m + n) / 2) * log1p(m * x / n) - logbeta(m / 2, n / 2)
    return exp(lf)
end

# Probabilities (p, 1 - p) for the lower tail from R's (p, lower_tail, log_p)
function _lower_pq(p, lower_tail, log_p)
    if log_p
        pl, ql = exp(p), -expm1(p)
    else
        pl, ql = p, 0.5 - p + 0.5
    end
    return lower_tail ? (pl, ql) : (ql, pl)
end

# R_Q_P01_boundaries(p, left, right): returns the boundary value or nothing
function _q_boundaries(p, left, right, lower_tail, log_p)
    if log_p
        p > 0 && return NaN
        p == 0 && return lower_tail ? right : left
        p == -Inf && return lower_tail ? left : right
    else
        (p < 0 || p > 1) && return NaN
        p == 0 && return lower_tail ? left : right
        p == 1 && return lower_tail ? right : left
    end
    return nothing
end

# log(1 - exp(x)) for x <= 0, R's R_Log1_Exp
_log1mexp(x) = x > -log(2.0) ? log(-expm1(x)) : log1p(-exp(x))

# The log probability of the smaller tail for R's (p, lower_tail, log_p):
# returns (use the lower tail?, its log probability)
function _small_tail(p, lower_tail, log_p)
    lp = log_p ? Float64(p) : log(Float64(p))
    lq = log_p ? _log1mexp(Float64(p)) : log1p(-Float64(p))
    llower, lupper = lower_tail ? (lp, lq) : (lq, lp)
    return llower <= lupper ? (true, llower) : (false, lupper)
end

# SpecialFunctions' inverses can miss, silently, in far tails. Check x0
# against the log tail function F (increasing if `increasing`) on (lo, hi)
# and, if it is off, bracket the root from x0 and solve F(x) = target.
function _fix_quantile(x0::Float64, F, target::Float64, increasing::Bool, lo::Float64, hi::Float64)
    s = increasing ? 1.0 : -1.0
    g(x) = s * (F(x) - target)          # increasing in x
    x0 = isfinite(x0) ? clamp(x0, lo, hi) : (isfinite(hi) ? (lo + hi) / 2 : lo + 1)
    g0 = g(x0)
    isfinite(g0) && abs(g0) <= 1e-10 * max(1.0, abs(target)) && return x0
    a, b = x0, x0
    ga, gb = g0, g0
    for _ in 1:3000
        if gb < 0 || isnan(gb)
            a, ga = b, gb
            b = isfinite(hi) ? b + (hi - b) / 2 : 2b + 1
            b == a && break
            gb = g(b)
        elseif ga > 0 || isnan(ga)
            b, gb = a, ga
            a = lo + (a - lo) / 16
            a == b && break
            ga = g(a)
        else
            break
        end
    end
    # A lower end where the log tail is -Inf (an underflowed probability):
    # step down geometrically from the upper end instead
    if !(isfinite(ga) && ga <= 0) && isfinite(gb) && gb >= 0
        a = b
        for _ in 1:3000
            a = lo + (a - lo) / 16
            a == lo && break
            ga = g(a)
            isfinite(ga) && ga <= 0 && break
            ga > 0 && (b, gb = a, ga)
        end
    end
    (isfinite(ga) && isfinite(gb) && ga <= 0 <= gb) || return x0
    return zeroin2(g, a, b, ga, gb, 0.0, 1000)[1]
end

"""
    rqbeta(p, a, b; lower_tail=true, log_p=false)

Quantile of the beta distribution: SpecialFunctions' `beta_inc_inv`,
checked against [`rpbeta`](@ref) and corrected by root finding if needed.
"""
function rqbeta(p::Real, a::Real, b::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(p) || isnan(a) || isnan(b)) && return NaN
    bd = _q_boundaries(p, 0.0, 1.0, lower_tail, log_p)
    bd === nothing || return bd
    pl, ql = _lower_pq(p, lower_tail, log_p)
    x0 = beta_inc_inv(Float64(a), Float64(b), pl, ql)[1]
    lt, target = _small_tail(p, lower_tail, log_p)
    return _fix_quantile(x0, x -> rpbeta(x, a, b; lower_tail=lt, log_p=true), target, lt, 0.0, 1.0)
end

"""
    rqchisq(p, df; lower_tail=true, log_p=false)

Quantile of the chi-square distribution: SpecialFunctions' `gamma_inc_inv`,
checked against [`rpchisq`](@ref) and corrected by root finding if needed.
"""
function rqchisq(p::Real, df::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(p) || isnan(df)) && return NaN
    df < 0 && return NaN
    bd = _q_boundaries(p, 0.0, Inf, lower_tail, log_p)
    bd === nothing || return bd
    df == 0 && return 0.0
    pl, ql = _lower_pq(p, lower_tail, log_p)
    x0 = try
        2 * gamma_inc_inv(df / 2, pl, ql)
    catch e
        e isa DomainError || rethrow()
        Float64(df)
    end
    lt, target = _small_tail(p, lower_tail, log_p)
    return _fix_quantile(x0, x -> rpchisq(x, df; lower_tail=lt, log_p=true), target, lt, 0.0, Inf)
end

"""
    rqf(p, df1, df2; lower_tail=true, log_p=false)

R's `qf`, with its treatment of very large degrees of freedom.
"""
function rqf(p::Real, df1::Real, df2::Real; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(p) || isnan(df1) || isnan(df2)) && return NaN
    (df1 <= 0 || df2 <= 0) && return NaN
    bd = _q_boundaries(p, 0.0, Inf, lower_tail, log_p)
    bd === nothing || return bd
    if df1 <= df2 && df2 > 4e5
        isinf(df1) && return 1.0
        return rqchisq(p, df1; lower_tail, log_p) / df1
    end
    df1 > 4e5 && return df2 / rqchisq(p, df2; lower_tail=!lower_tail, log_p)
    q = (1 / rqbeta(p, df2 / 2, df1 / 2; lower_tail=!lower_tail, log_p) - 1) * (df2 / df1)
    return isnan(q) ? NaN : q
end

"""
    rqnorm(p; mean=0, sd=1, lower_tail=true, log_p=false)

R's `qnorm` (Wichura's AS 241, with R's asymptotic expansions for `log_p`
probabilities below about e^-729), for a normal with `mean` and `sd`.
"""
function rqnorm(p::Real; mean::Real=0.0, sd::Real=1.0, lower_tail::Bool=true, log_p::Bool=false)
    p = Float64(p)
    isnan(p) && return NaN
    bd = _q_boundaries(p, -Inf, Inf, lower_tail, log_p)
    bd === nothing || return bd
    p_ = log_p ? (lower_tail ? exp(p) : -expm1(p)) : (lower_tail ? p : 0.5 - p + 0.5)   # R_DT_qIv
    q = p_ - 0.5
    if abs(q) <= 0.425
        r = 0.180625 - q * q
        val = q * (((((((r * 2509.0809287301226727 + 33430.575583588128105) * r + 67265.770927008700853) * r +
                        45921.953931549871457) * r + 13731.693765509461125) * r + 1971.5909503065514427) * r +
                     133.14166789178437745) * r + 3.387132872796366608) /
               (((((((r * 5226.495278852854561 + 28729.085735721942674) * r + 39307.89580009271061) * r +
                    21213.794301586595867) * r + 5394.1960214247511077) * r + 687.1870074920579083) * r +
                 42.313330701600911252) * r + 1.0)
        return mean + sd * val
    end
    # r = sqrt(-log(min(p_, 1 - p_))), computed on the log scale when given
    lp = if log_p && ((lower_tail && q <= 0) || (!lower_tail && q > 0))
        p
    else
        log(q > 0 ? (log_p ? (lower_tail ? -expm1(p) : exp(p)) : (lower_tail ? 0.5 - p + 0.5 : p)) : p_)
    end
    r = sqrt(-lp)
    if r <= 5.0
        r -= 1.6
        val = (((((((r * 7.7454501427834140764e-4 + 0.0227238449892691845833) * r + 0.24178072517745061177) * r +
                   1.27045825245236838258) * r + 3.64784832476320460504) * r + 5.7694972214606914055) * r +
                4.6303378461565452959) * r + 1.42343711074968357734) /
              (((((((r * 1.05075007164441684324e-9 + 5.475938084995344946e-4) * r + 0.0151986665636164571966) * r +
                   0.14810397642748007459) * r + 0.68976733498510000455) * r + 1.6763848301838038494) * r +
                2.05319162663775882187) * r + 1.0)
    elseif r <= 27
        r -= 5.0
        val = (((((((r * 2.01033439929228813265e-7 + 2.71155556874348757815e-5) * r + 0.0012426609473880784386) * r +
                   0.026532189526576123093) * r + 0.29656057182850489123) * r + 1.7848265399172913358) * r +
                5.4637849111641143699) * r + 6.6579046435011037772) /
              (((((((r * 2.04426310338993978564e-15 + 1.4215117583164458887e-7) * r + 1.8463183175100546818e-5) * r +
                   7.868691311456132591e-4) * r + 0.0148753612908506148525) * r + 0.13692988092273580531) * r +
                0.59983220655588793769) * r + 1.0)
    elseif r >= 6.4e8
        val = r * sqrt(2.0)
    else
        # p is very close to 0 or 1 (R >= 4.3): asymptotic expansions
        s2 = -ldexp(lp, 1)
        x2 = s2 - log(2π * s2)
        if r < 36000.0
            x2 = s2 - log(2π * x2) - 2.0 / (2.0 + x2)
            if r < 840.0
                x2 = s2 - log(2π * x2) + 2 * log1p(-(1 - 1 / (4 + x2)) / (2.0 + x2))
                if r < 109.0
                    x2 = s2 - log(2π * x2) + 2 * log1p(-(1 - (1 - 5 / (6 + x2)) / (4.0 + x2)) / (2.0 + x2))
                    if r < 55.0
                        x2 = s2 - log(2π * x2) +
                             2 * log1p(-(1 - (1 - (5 - 9 / (8.0 + x2)) / (6.0 + x2)) / (4.0 + x2)) / (2.0 + x2))
                    end
                end
            end
        end
        val = sqrt(x2)
    end
    return mean + sd * (q < 0 ? -val : val)
end

# ---------------------------------------------------------------------------
# Root finding

"""
    zeroin2(f, ax, bx, fa, fb, tol, maxit) -> (root, iterations, estim_prec)

R's `R_zeroin2`: Brent's root finder on `[ax, bx]` given `f` at both ends.
`iterations` is -1 if `maxit` is reached.
"""
function zeroin2(f, ax::Float64, bx::Float64, fa::Float64, fb::Float64, tol::Float64, maxit::Int)
    a, b = ax, bx
    c, fc = a, fa
    fa == 0 && return (a, 0, 0.0)
    fb == 0 && return (b, 0, 0.0)
    it = maxit + 1
    while it > 0
        it -= 1
        prev_step = b - a
        if abs(fc) < abs(fb)
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        end
        tol_act = 2 * eps(Float64) * abs(b) + tol / 2
        new_step = (c - b) / 2
        if abs(new_step) <= tol_act || fb == 0
            return (b, maxit - it, abs(c - b))
        end
        if abs(prev_step) >= tol_act && abs(fa) > abs(fb)
            cb = c - b
            if a == c
                t1 = fb / fa
                p = cb * t1
                q = 1.0 - t1
            else
                q = fa / fc
                t1 = fb / fc
                t2 = fb / fa
                p = t2 * (cb * q * (q - t1) - (b - a) * (t1 - 1.0))
                q = (q - 1.0) * (t1 - 1.0) * (t2 - 1.0)
            end
            if p > 0
                q = -q
            else
                p = -p
            end
            if p < (0.75 * cb * q - abs(tol_act * q) / 2) && p < abs(prev_step * q / 2)
                new_step = p / q
            end
        end
        if abs(new_step) < tol_act
            new_step = new_step > 0 ? tol_act : -tol_act
        end
        a, fa = b, fb
        b += new_step
        fb = Float64(f(b))
        if (fb > 0 && fc > 0) || (fb < 0 && fc < 0)
            c, fc = a, fa
        end
    end
    return (b, -1, -1.0)
end

"""
    uniroot(f, lower, upper; tol=eps^0.25, maxiter=1000, f_lower=f(lower), f_upper=f(upper))

R's `uniroot` (without interval extension): the root of `f` in
`[lower, upper]`, where `f` changes sign.
"""
function uniroot(f, lower::Real, upper::Real; tol::Real=eps(Float64)^0.25, maxiter::Integer=1000,
                 f_lower=f(lower), f_upper=f(upper))
    lower < upper || throw(ArgumentError("lower < upper  is not fulfilled"))
    (isnan(f_lower) || isnan(f_upper)) && throw(ArgumentError("f() values at end points not finite"))
    f_lower * f_upper > 0 && throw(ArgumentError("f() values at end points not of opposite sign"))
    root, iter, prec = zeroin2(f, Float64(lower), Float64(upper), Float64(f_lower), Float64(f_upper),
                               Float64(tol), Int(maxiter))
    iter < 0 && @warn "_NOT_ converged in $maxiter iterations"
    return (root=root, iter=iter, estim_prec=prec)
end
