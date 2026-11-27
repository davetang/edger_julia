# SPDX-License-Identifier: GPL-2.0-or-later
#
# Quasi-likelihood fits and tests against test/reference/cases/ql.R

let case = "ql"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    ng, nlib = size(counts)
    gn = ["g$i" for i in 1:ng]
    y = DGEList(counts; group, norm_factors=r("norm_factors"), rownames=gn)
    Xm, Xn = EdgeR.group_design(group)
    X = DataFrame(Xm, Xn)
    XB = DataFrame(r("XB"), ["(Intercept)", "groupB", "groupC", "batch2", "batch3"])
    XBm = Matrix(XB)
    A = r("AveLogCPM")
    W = r("W")
    disp_in = r("disp_in")
    tol = (rtol=RTOL_ITER, atol=1e-10)
    # F statistics near zero are differences of nearly equal deviances
    ttol = (tol..., cols=(F=(rtol=RTOL_ITER, atol=1e-8),))
    RTOL_FLAT = 1e-6
    # Outputs downstream of a dispersion estimated by glmQLFit itself inherit
    # its flat-optimum noise: about 3e-8 relative in the dispersion, 7e-8 in
    # s2_post and p-values
    chain = (rtol=1e-6, atol=1e-10)

    @testset "QL weights (Chebyshev branches)" begin
        qy, qmu, phi = r("qlw_y"), r("qlw_mu"), r("qlw_phi")
        D1 = ones(2, 1)
        d = EdgeR.expand(phi, size(qy)...; byrow=false)
        for (name, prior, w) in (("qlw", 1.0, 1.0), ("qlw_prior", 1.7, [0.5 2.0]))
            out = EdgeR.compute_adjust_vec(qy, qmu, D1, d, prior, EdgeR.expand(w, size(qy)...; byrow=true))
            @test close_to_ref(out.df, r("$(name)_df"); rtol=1e-13, atol=1e-15)
            @test close_to_ref(out.deviance, r("$(name)_dev"); rtol=1e-12, atol=1e-15)
            @test close_to_ref(out.s2, r("$(name)_s2"); rtol=1e-12, atol=1e-15)
        end
    end

    w1 = EdgeR.compress_weights(counts, nothing)
    @testset "adjusted deviances and average QL dispersion" begin
        fit0 = glmFit(y; design=X, dispersion=disp_in, prior_count=0)
        d = EdgeR.compress_dispersions(counts, disp_in)
        @test close_to_ref(EdgeR.compute_ave_qd(counts, fit0.fitted_values, Xm, d, A, w1), r("aveqd"); rtol=1e-12)
        out = EdgeR.compute_adjust_vec(counts, fit0.fitted_values, Xm, d, 1.3, w1)
        @test close_to_ref(out.df, r("adj_df"); tol...)
        @test close_to_ref(out.deviance, r("adj_dev"); tol...)
        @test close_to_ref(out.s2, r("adj_s2"); tol...)
        fitB = glmFit(y; design=XB, dispersion=0.1, prior_count=0)
        outB = EdgeR.compute_adjust_vec(counts, fitB.fitted_values, XBm, EdgeR.compress_dispersions(counts, 0.1), 1.1, w1)
        @test close_to_ref(outB.df, r("adjB_df"); tol...)
        @test close_to_ref(outB.deviance, r("adjB_dev"); tol...)
        @test close_to_ref(outB.s2, r("adjB_s2"); tol...)
    end

    @testset "Cox-Reid dispersion of the top genes" begin
        # Brent's method on a flat sum of adjusted profile likelihoods (as
        # for prior_df in test_dispersion.jl): the sums agree with R's to
        # ~1e-13 relative, the optimum to ~1e-8
        off = EdgeR.compress_offsets(counts; offset=getOffset(y))
        @test close_to_ref(EdgeR.coxreid_disp_top(counts, off, w1, Xm, A), r("crtop"); rtol=RTOL_FLAT)
        wW = EdgeR.compress_weights(counts, W)
        @test close_to_ref(EdgeR.coxreid_disp_top(counts, off, wW, XBm, A), r("crtopB"); rtol=RTOL_FLAT)
    end

    function check_fit(name, f; t=tol)
        @test close_to_ref(f.dispersion, r("$(name)_dispersion"); t...)
        @test close_to_ref(f.df_prior, r("$(name)_df_prior"); t...)
        @test close_to_ref(f.s2_prior, r("$(name)_s2_prior"); t...)
        @test close_to_ref(f.s2_post, r("$(name)_s2_post"); t...)
        @test close_to_ref(f.coefficients, r("$(name)_coefficients"); t..., na_as_nan=true)
        @test close_to_ref(f.deviance, r("$(name)_deviance"); t..., atol=1e-9)
        if has_ref(case, "$(name)_aveqd")
            @test close_to_ref(f.average_ql_dispersion, r("$(name)_aveqd"); t...)
            @test close_to_ref(f.df_residual_adj, r("$(name)_df_adj"); t...)
            @test close_to_ref(f.deviance_adj, r("$(name)_dev_adj"); t..., atol=1e-9)
            @test f.df_residual_zeros === nothing
        else
            @test f.df_residual_zeros == r("$(name)_df_zeros")
            @test f.average_ql_dispersion === nothing
        end
    end

    f = glmQLFit(y; design=X, dispersion=disp_in)
    fl = glmQLFit(y; design=X, dispersion=disp_in, legacy=true)
    flr = glmQLFit(y; design=X, dispersion=disp_in, legacy=true, robust=true)
    fB = glmQLFit(counts; design=XB, dispersion=0.1, offset=r("offmat"), weights=W, rownames=gn)
    f_default = glmQLFit(y)

    @testset "glmQLFit" begin
        check_fit("fit", f)
        check_fit("fit_robust", glmQLFit(y; design=X, dispersion=disp_in, robust=true))
        check_fit("fit_notrend", glmQLFit(y; design=X, dispersion=disp_in, abundance_trend=false))
        check_fit("fit_cov", glmQLFit(y; design=X, dispersion=disp_in, covariate_trend=r("cov")))
        check_fit("fitB", fB)
        check_fit("fit_legacy", fl)
        check_fit("fit_legacy_robust", flr)
        # The NB dispersion estimated by glmQLFit itself (see above)
        check_fit("fit_default", f_default; t=chain)
        check_fit("fitB_est", glmQLFit(counts; design=XB, offset=r("offmat"), weights=W, rownames=gn); t=chain)
        @test f.AveLogCPM ≈ A rtol = 1e-14
        @test f.samples === y.samples && f.rownames == gn
        @test_throws ArgumentError glmQLFit(y; design=X, legacy=true)    # no dispersion to use
    end

    # Most reference tables leave out the gene names and logCPM (see ql.R)
    slim(tab, name) = has_ref(case, "$(name)_table") && haskey(r("$(name)_table"), :logCPM) ? tab :
                      select(tab, Not([:rownames, :logCPM]))
    function check_test(name, t; tt=ttol)
        @test check_table(slim(t.table, name), r("$(name)_table"); tt...)
        @test close_to_ref(t.df_total, r("$(name)_df_total"); rtol=tt.rtol)
        c = t.comparison
        @test (c isa AbstractString ? [c] : c) == r("$(name)_comparison")
    end

    @testset "glmQLFTest" begin
        check_test("qlf", glmQLFTest(f))
        check_test("qlf_name", glmQLFTest(f; coef="groupB"))
        check_test("qlf_two", glmQLFTest(f; coef=2:3))
        check_test("qlf_contrast", glmQLFTest(f; contrast=[0, -1, 1]))
        check_test("qlf_contrasts", glmQLFTest(f; contrast=[0 0; 1 -1; 0 1]))
        check_test("qlf_upshot", glmQLFTest(f; lfc=1))
        check_test("qlf_treat", glmQLFTest(f; lfc=1, upshot=false))
        check_test("qlf_upshot_two", glmQLFTest(f; coef=2:3, lfc=0.5))
        check_test("qlf_fc", glmQLFTest(f; contrast=[0, -1, 1], fc=1.5))
        check_test("qlf_robust", glmQLFTest(glmQLFit(y; design=X, dispersion=disp_in, robust=true); coef=2))
        check_test("qlfB", glmQLFTest(fB; coef=3))
        check_test("qlfB_upshot", glmQLFTest(fB; coef=2, lfc=0.7))
        @test EdgeR.isBelowPoissonBound(fl) == r("below_bound")
        check_test("qlf_legacy", glmQLFTest(fl))
        check_test("qlf_legacy_nobound", glmQLFTest(fl; poisson_bound=false))
        check_test("qlf_legacy_contrast", glmQLFTest(fl; contrast=[0, -1, 1]))
        check_test("qlf_legacy_robust", glmQLFTest(flr; coef=2))
        check_test("qlf_default", glmQLFTest(f_default); tt=(chain..., cols=(F=(chain..., atol=1e-6),)))
        t = glmQLFTest(f; lfc=1)
        @test t.lfc == [1.0] && t.df_test == 1 && t.counts === nothing
        @test glmQLFTest(f).lfc === nothing
        @test_throws ArgumentError glmQLFTest(glmFit(y; design=X, dispersion=0.1))
        @test_throws ArgumentError glmQLFTest(f; lfc=-1)
    end

    @testset "glmTreat" begin
        check(name, t; tt=ttol) = (@test check_table(slim(t.table, name), r("$(name)_table"); tt...);
                                   @test [t.comparison] == r("$(name)_comparison"))
        check("treat_ql", glmTreat(f; coef=2, lfc=1))
        check("treat_ql_worst", glmTreat(f; coef=3, lfc=0.5, null="worst.case"))
        check("treat_ql_contrast", glmTreat(f; contrast=[0, -1, 1], lfc=log2(1.5)))
        check("treat_ql_legacy", glmTreat(fl; coef=2, lfc=1, legacy=true))
        check("treat_ql_legacy_bound", glmTreat(fl; coef=3, lfc=log2(1.5)))
        fit_lrt = glmFit(y; design=X, dispersion=disp_in)
        check("treat_lrt", glmTreat(fit_lrt; coef=2, lfc=1))
        check("treat_lrt_legacy", glmTreat(fit_lrt; coef=3, lfc=1, legacy=true))
        check("treat_lrt_worst", glmTreat(fit_lrt; coef=2, lfc=0.8, null="worst.case"))
        check("treat_lrt_unshrunk", glmTreat(glmFit(y; design=X, dispersion=disp_in, prior_count=0); coef=2, lfc=1))
        check("treat_lrt_levenberg", glmTreat(glmFit(y; design=XB, dispersion=0.1); coef=2, lfc=0.6))
        @test glmTreat(f; coef=2, lfc=1).lfc == 1.0
        @test glmTreat(f; coef=2, lfc=0).table == glmQLFTest(f; coef=2).table
        @test_throws ArgumentError glmTreat(f; lfc=-0.5)
    end

    @testset "User's Guide QL workflow" begin
        yy = DGEList(counts; group, rownames=gn)
        keep = filterByExpr(yy)
        @test keep == r("ug_keep")
        yy = normLibSizes(getindex(yy, keep, :; keep_lib_sizes=false))
        design = DataFrame([Float64.(group .== g) for g in ("A", "B", "C")], ["groupA", "groupB", "groupC"])
        yy = estimateDisp(yy; design, robust=true)
        @test close_to_ref(yy.common_dispersion, r("ug_common"); rtol=RTOL_ITER)
        @test close_to_ref(yy.trended_dispersion, r("ug_trended"); rtol=RTOL_ITER)
        @test close_to_ref(yy.tagwise_dispersion, r("ug_tagwise"); rtol=RTOL_ITER)
        @test close_to_ref(yy.prior_df, r("ug_prior_df"); rtol=RTOL_FLAT)
        fit = glmQLFit(yy; design, robust=true)
        check_fit("ug_fit", fit; t=chain)
        qlf = glmQLFTest(fit; contrast=[-1, 1, 0])
        ctol = (chain..., cols=(F=(chain..., atol=1e-6),))
        check_test("ug_qlf", qlf; tt=ctol)
        @test check_table(topTags(qlf).table, r("ug_top"); ctol...)
        @test decideTests(qlf) == r("ug_decide")
        tr = glmTreat(fit; contrast=[-1, 1, 0], lfc=log2(1.5))
        @test check_table(topTags(tr; n=20).table, r("ug_treat_top"); chain...)
        con = DataFrame("groupB - groupA" => [-1, 1, 0], "groupC - groupA" => [-1, 0, 1])
        @test check_table(topTags(glmQLFTest(fit; contrast=con); n=15).table, r("ug_anova_top"); ctol...)
    end
end
