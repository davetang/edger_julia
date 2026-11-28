# SPDX-License-Identifier: GPL-2.0-or-later
#
# glmLRT, topTags and decideTests against test/reference/cases/lrt.R

let case = "lrt"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    tol = (rtol=RTOL_ITER, atol=1e-10)

    function check_lrt(prefix, lrt)
        # LR is a difference of deviances in the hundreds, so last-bit
        # differences in the fits (another BLAS kernel) show at ~1e-10
        # absolute in a near-zero LR
        @test check_table(lrt.table, r("$(prefix)_table"); cols=(LR=(atol=1e-9,),), tol...)
        @test lrt.df_test == r("$(prefix)_df_test")
        expected = r("$(prefix)_comparison")
        # R's character(0) (no design names) is `nothing` here
        c = lrt.comparison
        @test (c === nothing ? String[] : c isa AbstractString ? [c] : c) == expected
    end

    y = DGEList(counts; group, norm_factors=r("norm_factors"), genes=DataFrame(Symbol=["G$i" for i in 1:size(counts, 1)]))
    y.common_dispersion = 0.09
    fit = glmFit(y)
    lrt = glmLRT(fit)

    @testset "two groups" begin
        check_lrt("two", lrt)
        @test check_table(glmLRT(fit; coef=1).table, r("coef1"); tol...)
        @test lrt.coefficients === lrt.fit.coefficients     # fit fields read through
        @test lrt.counts === nothing
    end

    @testset "topTags" begin
        @test check_table(topTags(lrt).table, r("top_default"); tol...)
        @test check_table(topTags(lrt; n=Inf).table, r("top_all"); tol...)
        @test check_table(topTags(lrt; n=25, sort_by="logFC").table, r("top_logFC"); tol...)
        @test check_table(topTags(lrt; n=25, sort_by="none", adjust_method="holm").table, r("top_none_holm"); tol...)
        @test check_table(topTags(lrt; n=Inf, p_value=0.05).table, r("top_sig"); tol...)
        for m in ("BY", "bonferroni", "hommel", "hochberg", "none")
            @test check_table(topTags(lrt; n=15, adjust_method=m).table, r("top_$m"); tol...)
        end
        tt = topTags(lrt)
        @test tt.comparison == "groupB" && tt.adjust_method == "BH" && tt.test == "glm"
        @test occursin("Coefficient:  groupB", sprint(show, MIME("text/plain"), tt))
        @test_throws ArgumentError topTags(lrt; adjust_method="nope")
    end

    @testset "decideTests" begin
        @test decideTests(lrt) == r("dt_default")
        @test decideTests(lrt; lfc=1) == r("dt_lfc")
        @test decideTests(lrt; adjust_method="holm", p_value=0.1) == r("dt_holm")
    end

    @testset "three groups: coefficients and contrasts" begin
        design3 = DataFrame(r("design3"), r("design3_names"))
        fit3 = glmFit(r("sparse_counts"); design=design3, dispersion=0.2)
        check_lrt("multi", glmLRT(fit3; coef=2:3))
        check_lrt("named", glmLRT(fit3; coef="group3c"))
        check_lrt("contrast", glmLRT(fit3; contrast=[0, -1, 1]))
        check_lrt("contrast_half", glmLRT(fit3; contrast=[0, 0.5, -1]))
        check_lrt("contrast2", glmLRT(fit3; contrast=[0 0; 1 -1; 0 1]))
        multi = glmLRT(fit3; coef=2:3)
        @test check_table(topTags(multi; n=20).table, r("multi_top"); tol...)
        @test decideTests(multi) == r("multi_dt")
        @test decideTests(multi; lfc=1) == r("multi_dt_lfc")
        @test_throws ArgumentError glmLRT(fit3; coef="nope")
        @test_throws ArgumentError glmLRT(fit3; contrast=[0, 0, 0])
    end

    @testset "general design" begin
        fitc = glmFit(counts; design=r("design"), dispersion=0.09)
        check_lrt("cov", glmLRT(fitc))
        check_lrt("cov_contrast", glmLRT(fitc; contrast=[0, 1, -1]))
    end
end
