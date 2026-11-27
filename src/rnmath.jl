# Ports of R 4.6's nmath functions needed by edgeR's classic pipeline
# (conditional likelihoods, q2qnbinom, the exact tests and binomTest):
#
# - lgammafn, gammafn, lgammacor, chebyshev_eval (lgamma.c, gamma.c,
#   lgammacor.c, chebyshev.c), lgamma1p, logcf, log1pmx (pgamma.c)
# - stirlerr, bd0, dbinom_raw, pow1p, dbinom, dnbinom, dnbinom_mu
#   (stirlerr.c, bd0.c, dbinom.c, dnbinom.c)
# - pbinom (pbinom.c), pgamma and qgamma (the tails from SpecialFunctions'
#   incomplete gamma, as for pchisq; the quantile from its inverse, checked
#   and then polished by Newton steps on the log scale, as R's qgamma ends)
# - the 2 x 2 chi-square test with Yates' correction (stats::chisq.test)
#
# The code follows R's operation by operation. As in R, `lgamma` inside
# stirlerr is the C library's (SpecialFunctions' `loggamma` here).
#
# R is GPL (>= 2).
#
# SPDX-License-Identifier: GPL-2.0-or-later

const _M_LN_SQRT_2PI = 0.918938533204672741780329736406
const _M_LN_2PI = 1.837877066409345483560659472811
const _M_LN_SQRT_PId2 = 0.225791352644727432363097614947

function _chebyshev_eval(x::Float64, a, n::Int)
    twox = x * 2
    b2 = b1 = b0 = 0.0
    for i in 1:n
        b2 = b1
        b1 = b0
        b0 = twox * b1 - b2 + a[n-i+1]
    end
    return (b0 - b2) * 0.5
end

const _GAMCS = (
    +0.8571195590989331421920062399942e-2, +0.4415381324841006757191315771652e-2,
    +0.5685043681599363378632664588789e-1, -0.4219835396418560501012500186624e-2,
    +0.1326808181212460220584006796352e-2, -0.1893024529798880432523947023886e-3,
    +0.3606925327441245256578082217225e-4, -0.6056761904460864218485548290365e-5,
    +0.1055829546302283344731823509093e-5, -0.1811967365542384048291855891166e-6,
    +0.3117724964715322277790254593169e-7, -0.5354219639019687140874081024347e-8,
    +0.9193275519859588946887786825940e-9, -0.1577941280288339761767423273953e-9,
    +0.2707980622934954543266540433089e-10, -0.4646818653825730144081661058933e-11,
    +0.7973350192007419656460767175359e-12, -0.1368078209830916025799499172309e-12,
    +0.2347319486563800657233471771688e-13, -0.4027432614949066932766570534699e-14,
    +0.6910051747372100912138336975257e-15, -0.1185584500221992907052387126192e-15)

const _ALGMCS = (+0.1666389480451863247205729650822e+0, -0.1384948176067563840732986059135e-4,
                 +0.9810825646924729426157171547487e-8, -0.1809129475572494194263306266719e-10,
                 +0.6221098041892605227126015543416e-13)

function _lgammacor(x::Float64)
    x < 10 && return NaN
    if x < 94906265.62425156
        tmp = 10 / x
        return _chebyshev_eval(tmp * tmp * 2 - 1, _ALGMCS, 5) / x
    end
    return 1 / (x * 12)
end

"""
    rgammafn(x)

R's `gamma` (`gammafn`).
"""
function rgammafn(x::Float64)
    isnan(x) && return x
    (x == 0 || (x < 0 && x == round(x))) && return NaN
    y = abs(x)
    if y <= 10
        n = trunc(Int, x)
        x < 0 && (n -= 1)
        y = x - n
        n -= 1
        value = _chebyshev_eval(y * 2 - 1, _GAMCS, 22) + 0.9375
        n == 0 && return value
        if n < 0
            y < 2.2474362225598545e-308 && return x > 0 ? Inf : -Inf
            for i in 0:(-n - 1)
                value /= (x + i)
            end
            return value
        end
        for i in 1:n
            value *= (y + i)
        end
        return value
    end
    x > 171.61447887182298 && return Inf
    x < -170.5674972726612 && return 0.0
    if y <= 50 && y == trunc(y)
        value = 1.0
        for i in 2:(trunc(Int, y) - 1)
            value *= i
        end
    else
        # R tests (2*y == (int)2*y), which always holds: stirlerr is used
        value = exp((y - 0.5) * log(y) - y + _M_LN_SQRT_2PI + _stirlerr(y))
    end
    x > 0 && return value
    sinpiy = sinpi(y)
    sinpiy == 0 && return Inf
    return -π / (y * sinpiy * value)
end

"""
    rlgammafn(x)

R's `lgamma` (`lgammafn`): log |Γ(x)|.
"""
function rlgammafn(x::Real)
    x = Float64(x)
    isnan(x) && return x
    x <= 0 && x == trunc(x) && return Inf
    y = abs(x)
    y < 1e-306 && return -log(y)
    y <= 10 && return log(abs(rgammafn(x)))
    y > 2.5327372760800758e+305 && return Inf
    if x > 0
        x > 1e17 && return x * (log(x) - 1.0)
        x > 4934720.0 && return _M_LN_SQRT_2PI + (x - 0.5) * log(x) - x
        return _M_LN_SQRT_2PI + (x - 0.5) * log(x) - x + _lgammacor(x)
    end
    sinpiy = abs(sinpi(y))
    sinpiy == 0 && return NaN
    return _M_LN_SQRT_PId2 + (x - 0.5) * log(y) - x - log(sinpiy) - _lgammacor(y)
end

# pgamma.c: continued fraction for sum_k x^k / (i + k d)
function _logcf(x::Float64, i::Float64, d::Float64, eps::Float64)
    scalefactor = 2.0^256
    c1 = 2 * d
    c2 = i + d
    c4 = c2 + d
    a1 = c2
    b1 = i * (c2 - i * x)
    b2 = d * d * x
    a2 = c4 * c2 - b2
    b2 = c4 * b1 - i * b2
    while abs(a2 * b1 - a1 * b2) > abs(eps * b1 * b2)
        c3 = c2 * c2 * x
        c2 += d
        c4 += d
        a1 = c4 * a2 - c3 * a1
        b1 = c4 * b2 - c3 * b1
        c3 = c1 * c1 * x
        c1 += d
        c4 += d
        a2 = c4 * a1 - c3 * a2
        b2 = c4 * b1 - c3 * b2
        if abs(b2) > scalefactor
            a1 /= scalefactor
            b1 /= scalefactor
            a2 /= scalefactor
            b2 /= scalefactor
        elseif abs(b2) < 1 / scalefactor
            a1 *= scalefactor
            b1 *= scalefactor
            a2 *= scalefactor
            b2 *= scalefactor
        end
    end
    return a2 / b2
end

# log(1 + x) - x, accurately for small x
function _log1pmx(x::Float64)
    if x > 1 || x < -0.79149064
        return log1p(x) - x
    end
    r = x / (2 + x)
    y = r * r
    if abs(x) < 1e-2
        two = 2.0
        return r * ((((two / 9 * y + two / 7) * y + two / 5) * y + two / 3) * y - x)
    end
    return r * (2 * y * _logcf(y, 3.0, 2.0, 1e-14) - x)
end

const _LGAMMA1P_COEFFS = (
    0.3224670334241132182362075833230126e-0, 0.6735230105319809513324605383715000e-1,
    0.2058080842778454787900092413529198e-1, 0.7385551028673985266273097291406834e-2,
    0.2890510330741523285752988298486755e-2, 0.1192753911703260977113935692828109e-2,
    0.5096695247430424223356548135815582e-3, 0.2231547584535793797614188036013401e-3,
    0.9945751278180853371459589003190170e-4, 0.4492623673813314170020750240635786e-4,
    0.2050721277567069155316650397830591e-4, 0.9439488275268395903987425104415055e-5,
    0.4374866789907487804181793223952411e-5, 0.2039215753801366236781900709670839e-5,
    0.9551412130407419832857179772951265e-6, 0.4492469198764566043294290331193655e-6,
    0.2120718480555466586923135901077628e-6, 0.1004322482396809960872083050053344e-6,
    0.4769810169363980565760193417246730e-7, 0.2271109460894316491031998116062124e-7,
    0.1083865921489695409107491757968159e-7, 0.5183475041970046655121248647057669e-8,
    0.2483674543802478317185008663991718e-8, 0.1192140140586091207442548202774640e-8,
    0.5731367241678862013330194857961011e-9, 0.2759522885124233145178149692816341e-9,
    0.1330476437424448948149715720858008e-9, 0.6422964563838100022082448087644648e-10,
    0.3104424774732227276239215783404066e-10, 0.1502138408075414217093301048780668e-10,
    0.7275974480239079662504549924814047e-11, 0.3527742476575915083615072228655483e-11,
    0.1711991790559617908601084114443031e-11, 0.8315385841420284819798357793954418e-12,
    0.4042200525289440065536008957032895e-12, 0.1966475631096616490411045679010286e-12,
    0.9573630387838555763782200936508615e-13, 0.4664076026428374224576492565974577e-13,
    0.2273736960065972320633279596737272e-13, 0.1109139947083452201658320007192334e-13)

"""
    rlgamma1p(a)

R's `lgamma1p`: log Γ(1 + a), accurately also for small `a`.
"""
function rlgamma1p(a::Float64)
    abs(a) >= 0.5 && return rlgammafn(a + 1)
    eulers_const = 0.5772156649015328606065120900824024
    c = 0.2273736845824652515226821577978691e-12
    lgam = c * _logcf(-a / 2, 42.0, 1.0, 1e-14)
    for i in 40:-1:1
        lgam = _LGAMMA1P_COEFFS[i] - a * lgam
    end
    return (a * lgam - eulers_const) * a - _log1pmx(a)
end

const _SFERR_HALVES = (
    0.0, 0.1534264097200273452913848, 0.0810614667953272582196702, 0.0548141210519176538961390,
    0.0413406959554092940938221, 0.03316287351993628748511048, 0.02767792568499833914878929,
    0.02374616365629749597132920, 0.02079067210376509311152277, 0.01848845053267318523077934,
    0.01664469118982119216319487, 0.01513497322191737887351255, 0.01387612882307074799874573,
    0.01281046524292022692424986, 0.01189670994589177009505572, 0.01110455975820691732662991,
    0.010411265261972096497478567, 0.009799416126158803298389475, 0.009255462182712732917728637,
    0.008768700134139385462952823, 0.008330563433362871256469318, 0.007934114564314020547248100,
    0.007573675487951840794972024, 0.007244554301320383179543912, 0.006942840107209529865664152,
    0.006665247032707682442354394, 0.006408994188004207068439631, 0.006171712263039457647532867,
    0.005951370112758847735624416, 0.005746216513010115682023589, 0.005554733551962801371038690)

const _S0 = 0.083333333333333333333
const _S1 = 0.00277777777777777777778
const _S2 = 0.00079365079365079365079365
const _S3 = 0.000595238095238095238095238
const _S4 = 0.0008417508417508417508417508
const _S5 = 0.0019175269175269175269175262
const _S6 = 0.0064102564102564102564102561
const _S7 = 0.029550653594771241830065352
const _S8 = 0.17964437236883057316493850
const _S9 = 1.3924322169059011164274315
const _S10 = 13.402864044168391994478957
const _S11 = 156.84828462600201730636509
const _S12 = 2193.1033333333333333333333
const _S13 = 36108.771253724989357173269
const _S14 = 691472.26885131306710839498
const _S15 = 15238221.539407416192283370
const _S16 = 382900751.39141414141414141

# stirlerr(n) = log(n!) - log(sqrt(2 pi n) (n/e)^n)
function _stirlerr(n::Float64)
    if n <= 23.5
        nn = n + n
        n <= 15.0 && nn == trunc(nn) && return _SFERR_HALVES[trunc(Int, nn)+1]
        if n <= 5.25
            if n >= 1.0
                l_n = log(n)
                return loggamma(n) + n * (1 - l_n) + ldexp(l_n - _M_LN_2PI, -1)
            end
            return rlgamma1p(n) - (n + 0.5) * log(n) + n - _M_LN_SQRT_2PI
        end
        nn = n * n
        n > 12.8 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - _S6 / nn) / nn) / nn) / nn) / nn) / nn) / n
        n > 12.3 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - _S7 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
        n > 8.9 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - (_S7 - _S8 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
        n > 7.3 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - (_S7 - (_S8 - (_S9 - _S10 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
        n > 6.6 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - (_S7 - (_S8 - (_S9 - (_S10 - (_S11 - _S12 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
        n > 6.1 && return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - (_S7 - (_S8 - (_S9 - (_S10 - (_S11 - (_S12 - (_S13 - _S14 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
        return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - (_S5 - (_S6 - (_S7 - (_S8 - (_S9 - (_S10 - (_S11 - (_S12 - (_S13 - (_S14 - (_S15 - _S16 / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / nn) / n
    end
    nn = n * n
    n > 15.7e6 && return _S0 / n
    n > 6180 && return (_S0 - _S1 / nn) / n
    n > 205 && return (_S0 - (_S1 - _S2 / nn) / nn) / n
    n > 86 && return (_S0 - (_S1 - (_S2 - _S3 / nn) / nn) / nn) / n
    n > 27 && return (_S0 - (_S1 - (_S2 - (_S3 - _S4 / nn) / nn) / nn) / nn) / n
    return (_S0 - (_S1 - (_S2 - (_S3 - (_S4 - _S5 / nn) / nn) / nn) / nn) / nn) / n
end

# bd0(x, np) = x log(x/np) + np - x, accurately
function _bd0(x::Float64, np::Float64)
    (!isfinite(x) || !isfinite(np) || np == 0.0) && return NaN
    if abs(x - np) < 0.1 * (x + np)
        d = x - np
        v = d / (x + np)
        if d != 0.0 && v == 0.0
            x_ = ldexp(x, -2)
            n_ = ldexp(np, -2)
            v = (x_ - n_) / (x_ + n_)
        end
        s = ldexp(d, -1) * v
        abs(ldexp(s, 1)) < floatmin(Float64) && return ldexp(s, 1)
        ej = x * v
        v *= v
        for j in 1:999
            ej *= v
            s_ = s
            s += ej / ((j << 1) + 1)
            s == s_ && return ldexp(s, 1)
        end
    end
    lg_x_n = isfinite(x / np) ? log(x / np) : (log(x) - log(np))
    return x > np ? x * (lg_x_n - 1.0) + np : x * lg_x_n + np - x
end

# (1 + x)^y accurately for small |x|
function _pow1p(x::Float64, y::Float64)
    isnan(y) && return x == 0 ? 1.0 : y
    if 0 <= y && y == trunc(y) && y <= 4.0
        k = trunc(Int, y)
        k == 0 && return 1.0
        k == 1 && return x + 1.0
        k == 2 && return x * (x + 2.0) + 1.0
        k == 3 && return x * (x * (x + 3.0) + 3.0) + 1.0
        return x * (x * (x * (x + 4.0) + 6.0) + 4.0) + 1.0
    end
    xp1 = x + 1.0
    x_ = xp1 - 1.0
    (x_ == x || abs(x) > 0.5 || isnan(x)) && return xp1^y
    return exp(y * log1p(x))
end

_dexp(x, log_p) = log_p ? x : exp(x)

function _dbinom_raw(x::Float64, n::Float64, p::Float64, q::Float64, log_p::Bool)
    p == 0 && return x == 0 ? _d1(log_p) : _d0(log_p)
    q == 0 && return x == n ? _d1(log_p) : _d0(log_p)
    if x == 0
        n == 0 && return _d1(log_p)
        if p > q
            return log_p ? n * log(q) : q^n
        else
            return log_p ? n * log1p(-p) : _pow1p(-p, n)
        end
    end
    if x == n
        if p > q
            return log_p ? n * log1p(-q) : _pow1p(-q, n)
        else
            return log_p ? n * log(p) : p^n
        end
    end
    (x < 0 || x > n) && return _d0(log_p)
    if !isfinite(n)
        isfinite(x) && return _d0(log_p)
        n = floatmax(Float64)
    end
    lc = _stirlerr(n) - _stirlerr(x) - _stirlerr(n - x) - _bd0(x, n * p) - _bd0(n - x, n * q)
    lf = _M_LN_2PI + log(x) + log1p(-x / n)
    return _dexp(lc - 0.5 * lf, log_p)
end

_nonint(x) = abs(x - round(x)) > 1e-9 * max(1.0, abs(x))

"""
    rdbinom(x, n, p; log_p=false)

R's `dbinom`.
"""
function rdbinom(x::Real, n::Real, p::Real; log_p::Bool=false)
    x, n, p = Float64(x), Float64(n), Float64(p)
    (isnan(x) || isnan(n) || isnan(p)) && return x + n + p
    (p < 0 || p > 1 || n < 0 || _nonint(n)) && return NaN
    _nonint(x) && return _d0(log_p)
    (x < 0 || !isfinite(x)) && return _d0(log_p)
    return _dbinom_raw(round(x), round(n), p, 1 - p, log_p)
end

"""
    rdnbinom(x, size, prob; log_p=false)

R's `dnbinom` with the `prob` parametrization.
"""
function rdnbinom(x::Real, size::Real, prob::Real; log_p::Bool=false)
    x, size, prob = Float64(x), Float64(size), Float64(prob)
    (isnan(x) || isnan(size) || isnan(prob)) && return x + size + prob
    (prob <= 0 || prob > 1 || size < 0) && return NaN
    _nonint(x) && return _d0(log_p)
    (x < 0 || !isfinite(x)) && return _d0(log_p)
    x = round(x)
    if x == 0
        size == 0 && return _d1(log_p)
        return log_p ? size * log(prob) : prob^size
    end
    isfinite(size) || (size = floatmax(Float64))
    if x < 1e-10 * size
        xx2s = x < sqrt(floatmax(Float64)) ? ldexp(x * (x - 1), -1) / size : x * (ldexp(x, -1) / size)
        return _dexp(size * log(prob) + x * (log(size) + log1p(-prob)) - rlgamma1p(x) + log1p(xx2s), log_p)
    end
    p = log_p ? (x < size ? log1p(-x / (size + x)) : log(size / (size + x))) : size / (size + x)
    ans = _dbinom_raw(size, x + size, prob, 1 - prob, log_p)
    return log_p ? p + ans : p * ans
end

"""
    rdnbinom_mu(x, size, mu; log_p=false)

R's `dnbinom` with the `mu` parametrization (`dnbinom_mu`).
"""
function rdnbinom_mu(x::Real, size::Real, mu::Real; log_p::Bool=false)
    x, size, mu = Float64(x), Float64(size), Float64(mu)
    (isnan(x) || isnan(size) || isnan(mu)) && return x + size + mu
    (mu < 0 || size < 0) && return NaN
    _nonint(x) && return _d0(log_p)
    (x < 0 || !isfinite(x)) && return _d0(log_p)
    x == 0 && size == 0 && return _d1(log_p)
    x = round(x)
    if !isfinite(size)
        # Poisson limit (R uses dpois_raw, not ported; not reached by edgeR)
        return _dexp(x * log(mu) - mu - rlgammafn(x + 1), log_p)
    end
    x == 0 && return _dexp(size * (size < mu ? log(size / (size + mu)) : log1p(-mu / (size + mu))), log_p)
    if x < 1e-10 * size
        p = size < mu ? log(size / (1 + size / mu)) : log(mu / (1 + mu / size))
        xx2s = x < sqrt(floatmax(Float64)) ? ldexp(x * (x - 1), -1) / size : x * (ldexp(x, -1) / size)
        return _dexp(x * p - mu - rlgamma1p(x) + log1p(xx2s), log_p)
    end
    p = log_p ? (x < size ? log1p(-x / (size + x)) : log(size / (size + x))) : size / (size + x)
    ans = _dbinom_raw(size, x + size, size / (size + mu), mu / (size + mu), log_p)
    return log_p ? p + ans : p * ans
end

"""
    rpbinom(x, n, p; lower_tail=true, log_p=false)

R's `pbinom`.
"""
function rpbinom(x::Real, n::Real, p::Real; lower_tail::Bool=true, log_p::Bool=false)
    x, n, p = Float64(x), Float64(n), Float64(p)
    (isnan(x) || isnan(n) || isnan(p)) && return x + n + p
    (!isfinite(n) || !isfinite(p) || _nonint(n)) && return NaN
    n = round(n)
    (n < 0 || p < 0 || p > 1) && return NaN
    x < 0 && return _dt0(lower_tail, log_p)
    x = floor(x + 1e-7)
    n <= x && return _dt1(lower_tail, log_p)
    return rpbeta(p, x + 1, n - x; lower_tail=!lower_tail, log_p)
end

"""
    rpgamma(x, shape, scale=1; lower_tail=true, log_p=false)

R's `pgamma`, from SpecialFunctions' incomplete gamma, with log tails far
below `floatmin` from a series or continued fraction.
"""
function rpgamma(x::Real, shape::Real, scale::Real=1.0; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(x) || isnan(shape) || isnan(scale)) && return NaN
    (shape < 0 || scale <= 0) && return NaN
    x = Float64(x) / scale
    shape == 0 && return x <= 0 ? _dt0(lower_tail, log_p) : _dt1(lower_tail, log_p)
    x <= 0 && return _dt0(lower_tail, log_p)
    isinf(x) && return _dt1(lower_tail, log_p)
    p, q = gamma_inc(Float64(shape), x)
    v = lower_tail ? p : q
    if log_p
        v > 0.5 && return log1p(-(lower_tail ? q : p))
        v < 1e-280 && return _log_gamma_tail(Float64(shape), x, lower_tail)
        return log(v)
    end
    return v
end

"""
    rqgamma(p, shape, scale=1; lower_tail=true, log_p=false)

Quantile of the gamma distribution: SpecialFunctions' `gamma_inc_inv`,
checked against [`rpgamma`](@ref), then refined by Newton steps on the log
scale until the step is below 1e-15 relative (as R's `qgamma` finishes).
"""
function rqgamma(p::Real, shape::Real, scale::Real=1.0; lower_tail::Bool=true, log_p::Bool=false)
    (isnan(p) || isnan(shape) || isnan(scale)) && return NaN
    bd = _q_boundaries(p, 0.0, Inf, lower_tail, log_p)
    bd === nothing || return bd
    (shape < 0 || scale <= 0) && return NaN
    shape == 0 && return 0.0
    a = Float64(shape)
    pl, ql = _lower_pq(p, lower_tail, log_p)
    x0 = try
        gamma_inc_inv(a, pl, ql)
    catch e
        e isa DomainError || rethrow()
        a
    end
    lt, target = _small_tail(p, lower_tail, log_p)
    F(x) = rpgamma(x, a; lower_tail=lt, log_p=true)
    x = _fix_quantile(x0, F, target, lt, 0.0, Inf)
    lga = loggamma(a)
    for _ in 1:10
        (x > 0 && isfinite(x)) || break
        Fx = F(x)
        g = Fx - target
        (g == 0 || !isfinite(Fx)) && break
        # d log F / dx = ± f(x) / F(x)
        dlog = exp((a - 1) * log(x) - x - lga - Fx) * (lt ? 1.0 : -1.0)
        step = g / dlog
        xn = x - step
        xn <= 0 && (xn = x / 2)
        done = abs(xn - x) <= 1e-15 * abs(x)
        x = xn
        done && break
    end
    return scale * x
end

# stats::chisq.test(matrix(c(x11, x21, x12, x22), 2, 2))$p.value: Pearson's
# test with Yates' continuity correction
function _chisq_test_2x2(x11, x21, x12, x22)
    x = Float64[x11, x21, x12, x22]                # column-major, as R's matrix
    n = rsum(x)
    sr = (x[1] + x[3], x[2] + x[4])
    sc = (x[1] + x[2], x[3] + x[4])
    E = [sr[1] * sc[1] / n, sr[2] * sc[1] / n, sr[1] * sc[2] / n, sr[2] * sc[2] / n]
    yates = min(0.5, minimum(abs.(x .- E)))
    stat = rsum((abs.(x .- E) .- yates) .^ 2 ./ E)
    return rpchisq(stat, 1; lower_tail=false)
end
