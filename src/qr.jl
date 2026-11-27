# R's own QR decomposition (qr() with LAPACK = FALSE), used where edgeR or
# limma depend on its rank decision, column pivoting or Householder vectors:
# limma's nonEstimable and the contrast reparametrization in glmLRT.
#
# Port of LINPACK dqrdc2.f (modified by R core) and the qy part of dqrsl.f,
# from R's src/appl. dqrdc2 is GPL-2 | GPL-3 as part of R.
#
# SPDX-License-Identifier: GPL-2.0-or-later

"""
    RQR

The result of R's `qr(x)`: the compact factor `qr`, `rank`, `qraux` and the
column `pivot`, exactly as LINPACK `dqrdc2` leaves them.
"""
struct RQR
    qr::Matrix{Float64}
    rank::Int
    qraux::Vector{Float64}
    pivot::Vector{Int}
end

"""
    rqr(x; tol=1e-7)

R's `qr(x, tol)`: Householder QR with limited column pivoting (LINPACK
`dqrdc2`). Columns whose remaining norm falls below `tol` times their
original norm are moved to the end, which is how R decides the rank.
"""
function rqr(x::AbstractMatrix{<:Real}; tol::Real=1e-7)
    a = Matrix{Float64}(x)
    n, p = size(a)
    qraux = zeros(p)
    work = zeros(p, 2)
    jpvt = collect(1:p)
    if n > 0
        for j in 1:p
            qraux[j] = BLAS.nrm2(n, view(a, :, j), 1)
            work[j, 1] = qraux[j]
            work[j, 2] = qraux[j] == 0 ? 1.0 : qraux[j]
        end
    end
    lup = min(n, p)
    k = p + 1
    for l in 1:lup
        # Cycle negligible columns to the end
        while !(l >= k || qraux[l] >= work[l, 2] * tol)
            for i in 1:n
                t = a[i, l]
                for j in l+1:p
                    a[i, j-1] = a[i, j]
                end
                a[i, p] = t
            end
            i = jpvt[l]
            t = qraux[l]
            tt = work[l, 1]
            ttt = work[l, 2]
            for j in l+1:p
                jpvt[j-1] = jpvt[j]
                qraux[j-1] = qraux[j]
                work[j-1, 1] = work[j, 1]
                work[j-1, 2] = work[j, 2]
            end
            jpvt[p] = i
            qraux[p] = t
            work[p, 1] = tt
            work[p, 2] = ttt
            k -= 1
        end
        l == n && continue
        # Householder transformation for column l
        col = view(a, l:n, l)
        nrmxl = BLAS.nrm2(n - l + 1, col, 1)
        nrmxl == 0 && continue
        a[l, l] != 0 && (nrmxl = copysign(nrmxl, a[l, l]))
        BLAS.scal!(n - l + 1, 1.0 / nrmxl, col, 1)
        a[l, l] = 1.0 + a[l, l]
        # Apply to the remaining columns, updating the norms
        for j in l+1:p
            colj = view(a, l:n, j)
            t = -BLAS.dot(n - l + 1, col, 1, colj, 1) / a[l, l]
            BLAS.axpy!(n - l + 1, t, col, 1, colj, 1)
            if qraux[j] != 0
                tt = 1.0 - (abs(a[l, j]) / qraux[j])^2
                tt = max(tt, 0.0)
                if abs(tt) >= 1e-6
                    qraux[j] = qraux[j] * sqrt(tt)
                else
                    qraux[j] = BLAS.nrm2(n - l, view(a, l+1:n, j), 1)
                    work[j, 1] = qraux[j]
                end
            end
        end
        qraux[l] = a[l, l]
        a[l, l] = -nrmxl
    end
    k = min(k - 1, n)
    return RQR(a, k, qraux, jpvt)
end

"""
    qr_qy(q::RQR, y)

R's `qr.qy(q, y)`: multiply `y` (a vector or matrix with `size(q.qr, 1)`
rows) by Q (LINPACK `dqrsl`, job 10000, using the first `rank` reflectors).
"""
function qr_qy(q::RQR, y::AbstractVecOrMat{<:Real})
    x = copy(q.qr)
    n = size(x, 1)
    size(y, 1) == n || throw(DimensionMismatch("y must have $n rows"))
    out = Matrix{Float64}(reshape(y, n, :))
    ju = min(q.rank, n - 1)
    for c in axes(out, 2)
        qy = view(out, :, c)
        for jj in 1:ju
            j = ju - jj + 1
            q.qraux[j] == 0 && continue
            temp = x[j, j]
            x[j, j] = q.qraux[j]
            t = -BLAS.dot(n - j + 1, view(x, j:n, j), 1, view(qy, j:n), 1) / x[j, j]
            BLAS.axpy!(n - j + 1, t, view(x, j:n, j), 1, view(qy, j:n), 1)
            x[j, j] = temp
        end
    end
    return y isa AbstractVector ? vec(out) : out
end

"""
    nonEstimable(x; colnames=nothing)

Names of the columns of the design matrix `x` that cannot be estimated
because `x` is not of full column rank (limma's `nonEstimable`), or `nothing`
when every coefficient is estimable. Unnamed columns are numbered.
"""
function nonEstimable(x::AbstractMatrix{<:Real}; colnames=nothing)
    p = size(x, 2)
    q = rqr(x)
    q.rank < p || return nothing
    names = colnames === nothing ? string.(1:p) : String.(colnames)
    notest = names[q.pivot[q.rank+1:p]]
    blank = notest .== ""
    notest[blank] .= string.((q.rank+1:p)[blank])
    return notest
end
