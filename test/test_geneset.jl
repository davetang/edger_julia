# SPDX-License-Identifier: GPL-2.0-or-later
#
# Gene set tests against test/reference/cases/geneset.R

let case = "geneset"
    r(name) = ref(case, name)
    E = EdgeR
    counts = ref("ql", "counts")
    group = ref("ql", "group")
    gn = ["g$i" for i in 1:size(counts, 1)]
    y = DGEList(counts; group, norm_factors=r("norm_factors"), rownames=gn)
    y.common_dispersion = only(r("common"))
    y.trended_dispersion = r("trended")
    y.tagwise_dispersion = r("tagwise")
    y.AveLogCPM = r("AveLogCPM")
    design = DataFrame([Float64.(group .== g) for g in ("A", "B", "C")], ["A", "B", "C"])
    sets = [:upB => 1:20, :downC => 21:40, :random => Int.(r("set_random")), :ids => ["g5", "g17", "g33", "g98", "g150", "g151", "g152"]]
    tol = (rtol=RTOL_ITER, atol=1e-12)
    chain = (rtol=1e-6, atol=1e-12)          # downstream of glmQLFit's own dispersion
    quiet(f) = with_logger(f, NullLogger())

    @testset "z-scores" begin
        @test close_to_ref(zscoreNBinom(r("zq"), r("zsize"), r("zmu")), r("znb"); rtol=1e-12)
        z = quiet(() -> zscoreDGE(y; design, contrast=[-1, 1, 0]))
        @test close_to_ref(z, r("zdge"); rtol=1e-9, atol=1e-12)
        @test_logs (:warn, r"rows with all zero counts") zscoreDGE(y; design, contrast=2)
    end

    @testset "camera" begin
        @test check_table(quiet(() -> camera(y, sets; design, contrast=[-1, 1, 0])), r("camera"); tol...)
        @test check_table(quiet(() -> camera(y, sets; design, contrast="C")), r("camera_C"); tol...)
        @test check_table(quiet(() -> camera(y, sets; design, contrast=[-1, 0, 1], inter_gene_cor=NaN)), r("camera_est"); tol...)
        @test check_table(quiet(() -> camera(y, sets; design, contrast=[-1, 1, 0], use_ranks=true)), r("camera_ranks"); tol...)
        @test check_table(quiet(() -> camera(y, 1:20; design, contrast=[-1, 1, 0], sort=false)), r("camera_one"); tol...)
        fit = glmQLFit(y; design)
        @test check_table(quiet(() -> camera(fit, sets; contrast=[-1, 1, 0])), r("camera_glm"); chain...)
        fitl = glmQLFit(y; design, legacy=true)
        @test check_table(quiet(() -> camera(fitl, sets; contrast=[-1, 0, 1])), r("camera_glm_legacy"); tol...)
        z = r("zmat")
        X = Matrix(design)
        @test check_table(camera(z, sets[1:3]; design=X, contrast=[-1, 1, 0], weights=r("aw"), ID=gn), r("camera_default_w"); tol...)
        @test check_table((@test_logs (:warn,) camera(z, sets[1:3]; design=X, contrast=2, directional=false, ID=gn)),
                          r("camera_nondir"); tol...)
        rs = rankSumTestWithCorrelation(1:20, z[:, 4]; correlation=0.1, df=30)
        @test close_to_ref([rs.less, rs.greater], r("ranksum"); rtol=1e-12)
    end

    @testset "fry" begin
        @test check_table(quiet(() -> fry(y; index=sets, design, contrast=[-1, 1, 0])), r("fry"); tol...)
        fit = glmQLFit(y; design)
        @test check_table(quiet(() -> fry(fit; index=sets, contrast=[-1, 0, 1])), r("fry_glm"); chain...)
        @test check_table(quiet(() -> fry(y; index=21:40, design, contrast="C")), r("fry_one"); tol...)
        z = r("zmat")
        X = Matrix(design)
        for st in ("none", "residual.sd", "posterior.sd", "p2")
            @test check_table(fry(z; index=sets[1:3], design=X, contrast=[-1, 1, 0], standardize=st, ID=gn),
                              r("fry_default_" * replace(st, "." => "_")); tol...)
        end
        @test check_table(fry(z; index=sets[1:3], design=X, contrast=2, sort="mixed", ID=gn), r("fry_mixed"); tol...)
    end

    # Rotation p-values count rotated statistics above the observed one, so
    # with R's own normal deviates they agree exactly
    @testset "roast and mroast" begin
        nr(name) = r("$(name)_normals")
        function check_roast(name, res)
            @test res.p_value.P_Value == r("$(name)_p")
            @test close_to_ref(res.p_value.Active_Prop, r("$(name)_active"); rtol=1e-15)
            @test res.ngenes_in_set == only(r("$(name)_ngenes"))
        end
        mt = (rtol=1e-12, atol=1e-15)
        check_roast("roast", quiet(() -> roast(y; index=1:20, design, contrast=[-1, 1, 0], nrot=1100, normals=nr("roast"))))
        @test check_table(quiet(() -> mroast(y; index=sets, design, contrast=[-1, 1, 0], nrot=199, normals=nr("mroast"))),
                          r("mroast"); mt...)
        fitl = glmQLFit(y; design, legacy=true)
        @test check_table(quiet(() -> mroast(fitl; index=sets[1:2], contrast=[-1, 0, 1], nrot=99, sort="mixed",
                                             normals=nr("mroast_glm"))), r("mroast_glm"); mt...)
        z = r("zmat")
        X = Matrix(design)
        gw = r("gene_weights")
        check_roast("roast_floor", roast(z; index=1:20, design=X, contrast=2, set_statistic="floormean", nrot=199,
                                         normals=nr("roast_floor")))
        check_roast("roast_mean50", roast(z; index=1:20, design=X, contrast=[-1, 1, 0], set_statistic="mean50",
                                          gene_weights=gw, nrot=199, normals=nr("roast_mean50")))
        check_roast("roast_msq", roast(z; index=1:20, design=X, contrast=[-1, 1, 0], set_statistic="msq",
                                       gene_weights=gw, nrot=1500, normals=nr("roast_msq")))
        @test check_table(mroast(z; index=sets[1:3], design=X, contrast=2, trend=true, gene_weights=r("gene_weights_600"),
                                 nrot=199, sort="mixed", midp=false, ID=gn, normals=nr("mroast_trend")),
                          r("mroast_trend"); mt...)
        @test check_table(mroast(z; index=sets[1:3], design=X, contrast=3, robust=true, nrot=99, sort="none", ID=gn,
                                 normals=nr("mroast_robust")), r("mroast_robust"); mt...)
        # Julia's random numbers: valid p-values, and a list of sets goes to mroast
        res = roast(z; index=1:20, design=X, contrast=[-1, 1, 0], nrot=99, rng=Random.MersenneTwister(1))
        @test all(p -> 0 < p <= 1, res.p_value.P_Value)
        @test roast(z; index=sets[1:2], design=X, contrast=2, nrot=9, ID=gn) isa DataFrame
        @test_throws ArgumentError roast(z; index=1:20, design=X, nrot=99, normals=zeros(10))
    end

    @testset "romer and propTrueNull" begin
        nr(name) = r("$(name)_normals")
        rt = (rtol=1e-15, atol=0.0)          # counts of rotations: exact
        # From counts, the z-scores agree with R's to ~1e-12 rather than
        # exactly, and mean ranks can tie the observed value exactly, so one
        # rotation may count differently: allow one in nrot + 1
        one(nrot) = (rtol=0.0, atol=1.01 / (nrot + 1))
        @test check_table(quiet(() -> romer(y; index=sets[1:3], design, contrast=[-1, 1, 0], nrot=199,
                                            normals=nr("romer"))), r("romer"); one(199)...)
        fitl = glmQLFit(y; design, legacy=true)
        @test check_table(quiet(() -> romer(fitl; index=sets[1:3], contrast=[-1, 0, 1], nrot=99,
                                            normals=nr("romer_glm"))), r("romer_glm"); one(99)...)
        z = r("zmat")
        X = Matrix(design)
        @test check_table(romer(z; index=sets[1:3], design=X, contrast=2, set_statistic="floormean", nrot=199,
                                ID=gn, normals=nr("romer_floor")), r("romer_floor"); rt...)
        @test check_table(romer(z; index=sets[1:3], design=X, contrast=[-1, 1, 0], set_statistic="mean50", nrot=199,
                                ID=gn, normals=nr("romer_mean50")), r("romer_mean50"); rt...)
        @test check_table(romer(z; index=sets[1:3], design=X, contrast=3, shrink_resid=false, array_weights=r("aw"),
                                nrot=99, ID=gn, normals=nr("romer_noshrink")), r("romer_noshrink"); rt...)
        @test check_table(romer(z; index=1:20, design=X, contrast=2, nrot=99, normals=nr("romer_one")), r("romer_one"); rt...)
        rr = romer(z; index=sets[1:3], design=X, contrast=2, nrot=99, ID=gn, normals=nr("romer_top"))
        @test check_table(topRomer(rr; n=2, alternative="down"), r("romer_top_down"); rt...)
        @test check_table(topRomer(rr; alternative="mixed"), r("romer_top_mixed"); rt...)
        pz = 2 .* EdgeR.rpnorm.(-abs.(z[:, 4]))
        for m in ("lfdr", "mean", "hist")
            @test propTrueNull(pz; method=m) ≈ only(r("ptn_$m")) rtol = 1e-14
        end
        @test_throws ArgumentError propTrueNull(pz; method="convest")
    end
end
