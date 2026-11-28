# SPDX-License-Identifier: GPL-2.0-or-later
#
# R's qr, nonEstimable, NB deviance and p_adjust against
# test/reference/cases/numerics.R

let case = "numerics"
    r(name) = ref(case, name)

    @testset "R's qr and qr.qy" begin
        for nm in ("full", "deficient", "contrast", "tall")
            x = r("qr_$(nm)_x")
            q = EdgeR.rqr(x)
            # Beyond the rank, a column pivoted to the end holds rounding
            # noise below row `rank` (its Householder vector and qraux come
            # from ~1e-16 residuals), which differs with the BLAS kernel in
            # R as in Julia, and is never used: compare the rest
            k = q.rank
            R = r("qr_$(nm)_qr")
            @test close_to_ref(q.qr[:, 1:k], R[:, 1:k]; atol=1e-14)
            @test close_to_ref(q.qr[1:k, k+1:end], R[1:k, k+1:end]; atol=1e-14)
            @test close_to_ref(q.qraux[1:k], r("qr_$(nm)_qraux")[1:k]; atol=1e-14)
            @test q.rank == only(r("qr_$(nm)_rank"))
            @test q.pivot == r("qr_$(nm)_pivot")
            n = size(x, 1)
            @test close_to_ref(EdgeR.qr_qy(q, diagm((1:n) ./ 3)), r("qr_$(nm)_qy"); atol=1e-14)
        end
        x = r("qr_deficient_x")
        @test nonEstimable(x; colnames=["(Intercept)", "g", "notg", "cov"]) == r("nonestimable")
        @test nonEstimable(x) == r("nonestimable_unnamed")
        @test nonEstimable(r("qr_full_x")) === nothing
    end

    @testset "deviance" begin
        y, mu, disp, w = r("dev_y"), r("dev_mu"), r("dev_disp"), r("dev_w")
        # The NB unit deviance is a small difference of large terms when mu is
        # close to y, so a 1-ulp difference between Julia's and the C library's
        # log can show up at 1e-13 absolute: hence atol.
        dtol = (rtol=RTOL_EXACT, atol=1e-12)
        @test close_to_ref(nbinomDeviance(y, mu; dispersion=disp), r("deviance"); dtol...)
        @test close_to_ref(nbinomDeviance(y, mu; dispersion=disp, weights=w), r("deviance_weighted"); dtol...)
        @test close_to_ref(nbinomUnitDeviance(y, mu; dispersion=disp), r("unit_deviance"); dtol...)
        @test close_to_ref(nbinomDeviance(y[1, :], mu[1, :]; dispersion=0.2), r("deviance_vector"))
        @test_throws DimensionMismatch nbinomDeviance(y, mu[1:3, :])
    end

    @testset "p_adjust" begin
        p = r("p")
        for m in ("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none")
            @test close_to_ref(p_adjust(p; method=m), r("padj_$m"); na_as_nan=true)
        end
        @test close_to_ref(p_adjust(p; method="hommel", n=60), r("padj_hommel_n60"); na_as_nan=true)
        @test close_to_ref(p_adjust(p; method=:BH, n=60), r("padj_BH_n60"); na_as_nan=true)
        @test p_adjust([0.01]) == [0.01]
        @test_throws ArgumentError p_adjust(p; method="nope")
    end
end
