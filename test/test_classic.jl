# SPDX-License-Identifier: GPL-2.0-or-later
#
# The classic pipeline against test/reference/cases/classic.R

let case = "classic"
    r(name) = ref(case, name)
    E = EdgeR
    counts = r("counts")
    group = r("group")
    y = DGEList(counts; group, norm_factors=r("norm_factors"))
    lib = y.samples.lib_size .* y.samples.norm_factors
    tol = (rtol=RTOL_ITER, atol=1e-12)
    # The common dispersion maximizes a very flat conditional likelihood with
    # optimize(tol = 1e-6) on delta = dispersion / (1 + dispersion), about
    # 0.08 here: R's answer is itself only good to ~1e-5 relative. On the
    # same inputs Julia and R agree to ~6e-8 (tested at RTOL_FLAT); through
    # estimateCommonDisp's two passes the difference grows to ~5e-6 (tested
    # at RTOL_OPT). Later steps are tested from R's value.
    RTOL_FLAT = 1e-6
    RTOL_OPT = 2e-5
    common = only(r("cd_common"))

    @testset "R maths" begin
        @test E.rlgammafn.(r("lg_x")) == r("lgamma")              # bit for bit
        x = r("lg_x")
        @test E.rgammafn.(x[x .< 171.6]) == r("gamma")
        nb = r("nb_grid")
        @test close_to_ref(E.rdnbinom_mu.(nb.x, nb.size, nb.mu), r("dnbinom_mu"); rtol=1e-15)
        @test close_to_ref(E.rdnbinom.(nb.x, nb.size, nb.size ./ (nb.size .+ nb.mu)), r("dnbinom_prob"); rtol=1e-15)
        bb = r("bb_grid")
        @test close_to_ref(E.rdbinom.(bb.x, bb.n, bb.p), r("dbinom"); rtol=1e-15)
        @test close_to_ref(E.rpbinom.(bb.x, bb.n, bb.p), r("pbinom"); rtol=1e-13)
        g = r("pg_grid")
        @test close_to_ref(E.rpgamma.(g.x, g.shape, g.scale; lower_tail=false, log_p=true), r("pgamma_logupper"); rtol=1e-12)
        @test close_to_ref(E.rpgamma.(g.x, g.shape, g.scale; log_p=true), r("pgamma_loglower"); rtol=1e-12)
        q = r("qg_grid")
        @test close_to_ref(E.rqgamma.(q.lp, q.shape, q.scale; lower_tail=false, log_p=true), r("qgamma_logupper"); rtol=1e-12)
        @test close_to_ref(E.rqgamma.(q.lp, q.shape, q.scale; log_p=true), r("qgamma_loglower"); rtol=1e-12)
        @test E.rqnorm.([-1e6, -5000, -900, -730, -100]; mean=3, sd=2, lower_tail=false, log_p=true) == r("qnorm_far")
    end

    @testset "pseudo-counts" begin
        qx, im, om = r("q2q_x"), r("q2q_in"), r("q2q_out")
        @test close_to_ref(q2qnbinom(qx, im, om; dispersion=0.2), r("q2q"); rtol=1e-12, atol=1e-12)
        @test close_to_ref(q2qnbinom(qx, im, om; dispersion=range(0.01, 0.5; length=10)), r("q2q_vec"); rtol=1e-12, atol=1e-12)
        @test close_to_ref(q2qnbinom(qx, im, om), r("q2q_pois"); rtol=1e-12, atol=1e-12)
        eq = equalizeLibSizes(counts; group, dispersion=0.1, lib_size=lib)
        @test close_to_ref(eq.pseudo_counts, r("eq_pseudo"); rtol=1e-12, atol=1e-12)
        @test eq.pseudo_lib_size ≈ only(r("eq_lib")) rtol = 1e-14
        @test close_to_ref(equalizeLibSizes(counts).pseudo_counts, r("eq_default"); rtol=1e-12, atol=1e-12)
        @test_throws ArgumentError q2qnbinom(-qx, im, om)
    end

    eq = equalizeLibSizes(counts; group, dispersion=0.1, lib_size=lib)
    @testset "conditional likelihoods" begin
        ys = splitIntoGroups(eq.pseudo_counts[1:40, :]; group)
        @test length(ys) == 2 && size(ys[1]) == (40, 3)
        @test close_to_ref(condLogLikDerSize(ys[1], 7.5; der=0), r("cll_size_der0"); rtol=1e-13)
        # derivatives use SpecialFunctions' digamma and trigamma, not R's
        for k in 1:2
            @test close_to_ref(condLogLikDerSize(ys[1], 7.5; der=k), r("cll_size_der$k"); rtol=1e-10, atol=1e-12)
        end
        @test close_to_ref(condLogLikDerSize(ys[2], range(1, 20; length=40); der=0), r("cll_size_vec"); rtol=1e-13)
        for k in 0:2
            @test close_to_ref(condLogLikDerDelta(ys[2], 0.15; der=k), r("cll_delta_der$k"); rtol=1e-10, atol=1e-10)
        end
        @test close_to_ref([commonCondLogLikDerDelta(ys, d) for d in (0.01, 0.1, 0.4)], r("cll_common"); rtol=1e-13)
        @test close_to_ref([weightedCondLogLikDerDelta(ys, 0.08, t; prior_n=4) for t in (1, 7, 40)], r("cll_weighted"); rtol=1e-13)
        # R's pseudo-counts: differences of 1e-12 in them move this optimum by ~1e-5
        ysel = splitIntoGroups(r("eq_pseudo")[vec(sum(counts; dims=2)) .> 5, :]; group)
        opt = E.roptimize(d -> commonCondLogLikDerDelta(ysel, d), 1e-4, 100 / 101; maximum=true, tol=1e-6)
        @test close_to_ref(opt, r("cd_opt_same_input"); rtol=RTOL_FLAT)
    end

    yc = estimateCommonDisp(y)
    @testset "estimateCommonDisp" begin
        @test close_to_ref(yc.common_dispersion, common; rtol=RTOL_OPT)
        @test close_to_ref(estimateCommonDisp(counts; group, lib_size=lib, rowsum_filter=20), r("cd_matrix"); rtol=RTOL_OPT)
        ys8 = DGEList(r("sparse_counts"); group=r("sparse_group"), norm_factors=r("sparse_norm_factors"))
        @test close_to_ref(estimateCommonDisp(ys8).common_dispersion, r("cd_sparse"); rtol=RTOL_OPT)
        ys3 = DGEList(r("sparse_counts"); group=r("group3"), norm_factors=r("sparse3_norm_factors"))
        @test close_to_ref(estimateCommonDisp(ys3).common_dispersion, r("cd_sparse3"); rtol=RTOL_OPT)
        # From R's common dispersion, the pseudo-counts and AveLogCPM agree tightly
        yR = equalizeLibSizes(y; dispersion=common)
        @test close_to_ref(yR.pseudo_counts, r("cd_pseudo"); rtol=1e-12, atol=1e-12)
        @test yR.pseudo_lib_size ≈ only(r("cd_pseudo_lib")) rtol = 1e-14
        @test close_to_ref(yc.AveLogCPM, r("cd_AveLogCPM"); rtol=RTOL_OPT)
        yn = DGEList(counts[:, [1, 4]]; group=["A", "B"])
        @test_logs (:warn,) (@test isnan(estimateCommonDisp(yn).common_dispersion))
    end

    # The DGEList as R has it after estimateCommonDisp
    yR = copy(y)
    yR.common_dispersion = common
    yR = equalizeLibSizes(yR; dispersion=common)
    yR.AveLogCPM = aveLogCPM(yR; dispersion=common)
    yt = estimateTagwiseDisp(yR)
    @testset "estimateTagwiseDisp" begin
        @test close_to_ref(yt.tagwise_dispersion, r("td_movingave"); tol...)
        @test yt.prior_n == only(r("td_prior_n")) && yt.span == only(r("td_span"))
        @test close_to_ref(estimateTagwiseDisp(yR; trend="loess").tagwise_dispersion, r("td_loess"); tol...)
        @test close_to_ref(estimateTagwiseDisp(yR; trend="none", prior_df=5, grid_length=21, grid_range=(-8, 8)).tagwise_dispersion,
                           r("td_none"); tol...)
        # optimize() per gene: flat optima again
        @test close_to_ref(estimateTagwiseDisp(yR[1:30, :]; trend="none", method="optimize").tagwise_dispersion,
                           r("td_optimize"); rtol=RTOL_OPT)
        ys3 = DGEList(r("sparse_counts"); group=r("group3"), norm_factors=r("sparse3_norm_factors"))
        ys3.common_dispersion = only(r("cd_sparse3"))
        @test close_to_ref(estimateTagwiseDisp(ys3; span=0.4).tagwise_dispersion, r("td_sparse3"); tol...)
        @test_throws ArgumentError estimateTagwiseDisp(y)
        @test_throws ArgumentError estimateTagwiseDisp(yR; method="optimize")
        @test close_to_ref(maximizeQuadratic([1 3 2 0; 5 1 0 -1; 0 1 2 3; 1 2 2.5 2.4]), r("maxquad"); rtol=1e-15)
    end

    @testset "estimateDisp, classic mode" begin
        # The grid is built from pseudo-counts at an optimized dispersion, but
        # the results hardly depend on it (agreement ~1e-9)
        function check_edc(name, e)
            @test close_to_ref(e.common_dispersion, r("$(name)_common"); rtol=RTOL_ITER)
            has_ref(case, "$(name)_trended") && @test close_to_ref(e.trended_dispersion, r("$(name)_trended"); rtol=RTOL_ITER)
            @test close_to_ref(e.tagwise_dispersion, r("$(name)_tagwise"); rtol=RTOL_ITER)
            @test close_to_ref(e.prior_df, r("$(name)_prior_df"); rtol=RTOL_FLAT)
        end
        @test_logs (:info, "Using classic mode.") estimateDisp(y)
        check_edc("edc", estimateDisp(y))
        check_edc("edc_none", estimateDisp(y; trend_method="none", min_row_sum=0))
        check_edc("edc_movingave", estimateDisp(y; trend_method="movingave"))
        check_edc("edc_robust", estimateDisp(y; robust=true))
        ys3 = DGEList(r("sparse_counts"); group=r("group3"), norm_factors=r("sparse3_norm_factors"))
        check_edc("edc_sparse3", estimateDisp(ys3))
        e = @test_logs (:info,) (:warn,) estimateDisp(DGEList(counts[:, [1, 4]]; group=["A", "B"]))
        @test isnan(e.common_dispersion)
    end

    @testset "binomTest and exact tests" begin
        b1, b2 = r("b1"), r("b2")
        @test close_to_ref(binomTest(b1, b2; p=0.5), r("binom_half"); rtol=1e-13)
        @test close_to_ref(binomTest(b1, b2), r("binom"); rtol=1e-13)
        @test close_to_ref(binomTest(b1, b2; n1=1e5, n2=3e5), r("binom_p"); rtol=1e-13)
        yy1, yy2 = eq.pseudo_counts[:, 1:3], eq.pseudo_counts[:, 4:6]
        @test close_to_ref(exactTestDoubleTail(yy1, yy2; dispersion=0.1), r("etdt"); rtol=1e-12)
        @test close_to_ref(exactTestDoubleTail(yy1, yy2; dispersion=0.1, big_count=200), r("etdt_big"); rtol=1e-12)
        @test close_to_ref(exactTestBetaApprox(yy1, yy2; dispersion=0.1), r("etba"); rtol=1e-12)
        @test close_to_ref(exactTestByDeviance(eq.pseudo_counts[:, 1:2], yy2; dispersion=0.1), r("etdev"); rtol=1e-12)
    end

    function check_et(name, et; t=tol)
        @test check_table(et.table, r("$(name)_table"); t...)
        @test et.comparison == r("$(name)_comparison")
    end
    yRt = copy(yR)
    yRt.tagwise_dispersion = r("td_movingave")
    @testset "exactTest" begin
        check_et("et_common", exactTest(yR))
        check_et("et_tagwise", exactTest(yRt))
        check_et("et_trended_disp", exactTest(yRt; dispersion="common", pair=("B", "A")))
        check_et("et_numeric", exactTest(yRt; dispersion=range(0.05, 0.2; length=size(yRt, 1))))
        check_et("et_big", exactTest(yRt; big_count=100))
        check_et("et_prior", exactTest(yRt; prior_count=2))
        check_et("et_poisson", exactTest(yRt; dispersion=0))
        et = exactTest(yRt)
        @test check_table(topTags(et).table, r("et_top"); tol...)
        @test check_table(topTags(et; n=20, adjust_method="holm", sort_by="logFC").table, r("et_top_holm"); tol...)
        @test occursin("Comparison of groups:  B-A", sprint(show, MIME("text/plain"), topTags(et)))
        @test decideTests(et) == r("et_decide")              # edgeR's intent (see classic.R)
        @test decideTests(et; lfc=1) == r("et_decide_lfc")
        @test abs.(decideTests(et)) == r("et_decide_bug")    # what edgeR 5.0.0 returns, without the sign

        yu = DGEList(counts; group=["A", "A", "B", "B", "B", "B"], norm_factors=r("unequal_norm_factors"))
        yu.common_dispersion = only(r("unequal_common"))
        yu.AveLogCPM = aveLogCPM(yu)
        check_et("et_deviance", exactTest(yu; rejection_region="deviance"))
        smallp = exactTest(yu; rejection_region="smallp")
        check_et("et_smallp", smallp)
        # edgeR 5.0.0 gives every gene with counts the smallest of these p-values
        bug = r("et_smallp_bug")
        nz = vec(sum(counts; dims=2)) .> 0
        @test all(isapprox.(bug[nz], minimum(smallp.table.PValue); rtol=RTOL_ITER))
        ys3 = DGEList(r("sparse_counts"); group=r("group3"), norm_factors=r("sparse3_norm_factors"))
        ys3.common_dispersion = only(r("cd_sparse3"))
        check_et("et_three", exactTest(ys3; pair=(1, 3)))
        @test_throws ArgumentError exactTest(yR; pair=("A", "Z"))
        @test_throws ArgumentError exactTest(y)
    end

    @testset "User's Guide classic workflow" begin
        yg = DGEList(counts; group)
        keep = filterByExpr(yg)
        @test keep == r("ug_keep")
        yg = normLibSizes(getindex(yg, keep, :; keep_lib_sizes=false))
        yg = estimateDisp(yg)
        @test close_to_ref(yg.common_dispersion, r("ug_common"); rtol=RTOL_ITER)
        @test close_to_ref(yg.tagwise_dispersion, r("ug_tagwise"); rtol=RTOL_ITER)
        etg = exactTest(yg)
        @test check_table(topTags(etg).table, r("ug_top"); tol...)
        @test check_table(topTags(etg; n=Inf).table, r("ug_top_all"); tol...)
    end
end
