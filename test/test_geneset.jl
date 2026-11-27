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
end
