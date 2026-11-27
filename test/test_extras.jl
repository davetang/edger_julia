# SPDX-License-Identifier: GPL-2.0-or-later
#
# goodTuring, sumTechReps, thinCounts and the older GLM dispersion functions
# against test/reference/cases/extras.R

let case = "extras"
    r(name) = ref(case, name)
    E = EdgeR
    counts = ref("classic", "counts")
    group = ref("classic", "group")
    y = DGEList(counts; group, norm_factors=r("norm_factors"))
    tol = (rtol=RTOL_ITER, atol=1e-12)
    RTOL_FLAT = 1e-6

    @testset "goodTuring" begin
        for (name, x, conf) in (("g1", r("gt1"), 1.96), ("g2", r("gt2"), 1.96), ("g2_conf", r("gt2"), 1.0))
            g = goodTuring(x; conf)
            @test g.P0 ≈ only(r("$(name)_P0")) rtol = 1e-14
            @test close_to_ref(g.proportion, r("$(name)_proportion"); rtol=1e-13)
            @test g.count == r("$(name)_count") && g.n == r("$(name)_n") && g.n0 == only(r("$(name)_n0"))
        end
        @test close_to_ref(goodTuringProportions(counts[:, 1:3]), r("gtp"); rtol=1e-13)
    end

    @testset "sumTechReps" begin
        ID = ["s1", "s2", "s1", "s3", "s3", "s3"]
        st = sumTechReps(y; ID)
        @test st.counts == r("st_counts")
        @test close_to_ref(st.samples.lib_size, r("st_lib"); rtol=1e-15)
        @test close_to_ref(st.samples.norm_factors, r("st_nf"); rtol=1e-14)
        @test String.(st.samples.group) == r("st_group")
        @test st.colnames == r("st_names")
        yo = copy(y)
        yo.offset = r("offset")
        @test close_to_ref(sumTechReps(yo; ID).offset, r("st_offset"); rtol=1e-14)
        @test sumTechReps(counts, ID)[1] == r("st_matrix")
        @test sumTechReps(y) === y                   # no replicates
    end

    @testset "thinCounts" begin
        rng = Random.MersenneTwister(1)
        x = counts[1:50, :]
        t = thinCounts(x; rng)
        @test all(t .<= x) && all(t .>= 0)
        @test all(==(minimum(sum(x; dims=1))), sum(t; dims=1))
        t2 = thinCounts(x; target_size=[1000, 2000, 3000, 1000, 2000, 3000], rng)
        @test vec(sum(t2; dims=1)) == [1000, 2000, 3000, 1000, 2000, 3000]
        @test_throws ArgumentError thinCounts(x; target_size=10^9)
        big = fill(10_000, 200, 4)
        tb = thinCounts(big; prob=0.3, rng)
        @test all(tb .<= big)
        @test abs(sum(tb) / length(tb) - 3000) < 5      # mean of binomial(10000, 0.3)
        # the binomial sampler's mean and variance, both branches
        for (n, p) in ((5, 0.4), (40, 0.1), (1000, 0.37), (50, 0.9))
            s = [E._rbinom(rng, n, p) for _ in 1:20_000]
            @test abs(sum(s) / length(s) - n * p) < 4 * sqrt(n * p * (1 - p) / length(s))
            m = sum(s) / length(s)
            @test abs(sum((s .- m) .^ 2) / length(s) / (n * p * (1 - p)) - 1) < 0.05
        end
    end

    @testset "Nelder-Mead" begin
        o = E.nmmin(p -> 100 * (p[2] - p[1]^2)^2 + (1 - p[1])^2, [-1.2, 1])
        @test [o.par; o.value; o.counts; o.convergence] == r("nm_rosen")      # bit for bit
    end

    q = r("ql_counts")
    qg = r("ql_group")
    yq = DGEList(q; group=qg, norm_factors=r("ql_norm_factors"))
    X = EdgeR.group_design(qg)[1]
    @testset "Pearson and deviance dispersions" begin
        @test close_to_ref(estimateGLMCommonDisp(yq; design=X, method="Pearson").common_dispersion, r("pearson"); tol...)
        # uniroot on the mean deviance (tol 1e-5 in dispersion^0.25) takes
        # the same steps as R's here
        @test close_to_ref(estimateGLMCommonDisp(yq; design=X, method="deviance").common_dispersion, r("deviance"); tol...)
        @test close_to_ref(estimateGLMCommonDisp(q; design=X, offset=getOffset(yq), method="deviance", robust=true),
                           r("deviance_robust"); rtol=RTOL_FLAT)
        @test close_to_ref(estimateGLMCommonDisp(y; method="Pearson").common_dispersion, r("pearson_sim"); tol...)
    end

    @testset "estimateGLMTrendedDisp" begin
        u = r("jitter")
        A = aveLogCPM(yq)
        pos = vec(sum(q; dims=2)) .> 0
        cw = cutWithMinN(A[pos]; intervals=11, min_n=50, jitter=u)
        @test cw.group == r("cut_group")
        @test close_to_ref(cw.breaks, r("cut_breaks"); rtol=1e-14)
        # bin common dispersions are Brent optima (dispCoxReid): flat
        flat = (rtol=RTOL_FLAT, atol=1e-12)
        @test close_to_ref(estimateGLMTrendedDisp(yq; design=X, method="bin.spline", jitter=u).trended_dispersion,
                           r("trend_bin_spline"); flat...)
        @test close_to_ref(estimateGLMTrendedDisp(yq; design=X, method="bin.loess", jitter=u).trended_dispersion,
                           r("trend_bin_loess"); flat...)
        yt = estimateGLMTrendedDisp(yq; design=X, jitter=u)
        @test yt.trend_method == "bin.spline"
        @test close_to_ref(yt.trended_dispersion, r("trend_auto"); flat...)
        @test close_to_ref(estimateGLMTrendedDisp(y; method="bin.spline", jitter=r("jitter_sim")).trended_dispersion,
                           r("trend_sim_bin"); flat...)
        # Nelder-Mead on summed profile likelihoods follows R's path exactly
        # here (same number of evaluations)
        Xs = EdgeR.group_design(group)[1]
        pw = dispCoxReidPowerTrend(counts, Xs; offset=getOffset(y))
        pr = r("trend_power_par")
        @test close_to_ref(pw.dispersion, r("trend_power"); rtol=1e-12)
        @test pw.value ≈ pr[4] rtol = 1e-12
        @test pw.counts == pr[5]
        sp = dispCoxReidSplineTrend(counts, Xs; offset=getOffset(y))
        @test close_to_ref(sp.dispersion, r("trend_spline"); rtol=1e-12)
        @test sp.value ≈ r("trend_spline_par")[7] rtol = 1e-12
        @test sp.counts == r("trend_spline_par")[8]
    end

    @testset "estimateGLMRobustDisp" begin
        ur = r("jitter_robust")
        npos = count(vec(sum(q; dims=2)) .> 0)
        k = Ref(0)
        stream(n) = (s = ur[k[]+1:k[]+n]; k[] += n; s)
        rb = estimateGLMRobustDisp(yq; design=X, maxit=2, jitter=stream)
        @test k[] == 3npos
        @test close_to_ref(rb.weights, r("robust_weights"); rtol=RTOL_FLAT, atol=1e-10)
        @test close_to_ref(rb.trended_dispersion, r("robust_trended"); rtol=RTOL_FLAT)
        @test close_to_ref(rb.tagwise_dispersion, r("robust_tagwise"); rtol=RTOL_FLAT)
        k[] = 0
        rb2 = estimateGLMRobustDisp(yq; design=X, maxit=2, update_trend=false, residual_type="deviance", jitter=stream)
        @test close_to_ref(rb2.tagwise_dispersion, r("robust_dev_tagwise"); rtol=RTOL_FLAT)
    end
end
