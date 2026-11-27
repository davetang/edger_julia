# SPDX-License-Identifier: GPL-2.0-or-later
#
# filterByExpr against test/reference/cases/filterbyexpr.R

let case = "filterbyexpr"
    r(name) = ref(case, name)
    counts = r("sim_counts")
    group = r("sim_group")
    sparse = r("sparse_counts")
    sgroup = r("sparse_group")

    @testset "hat values" begin
        @test close_to_ref(EdgeR.hatvalues(r("design")), r("design_hat"); rtol=1e-10)
        @test close_to_ref(EdgeR.hatvalues(reshape(r("covariate"), :, 1)), r("covariate_hat"); rtol=1e-10)
    end

    @testset "simulated data" begin
        y = DGEList(counts; group, norm_factors=r("sim_norm_factors"))
        @test filterByExpr(y) == r("dge")
        @test filterByExpr(counts; group) == r("group")
        @test (@test_logs (:info, r"No group or design") filterByExpr(counts)) == r("nogroup")
        @test filterByExpr(counts; design=r("design")) == r("design_keep")
        D = r("design")
        @test filterByExpr(counts; design=DataFrame(D, ["c$j" for j in axes(D, 2)])) == r("design_keep")
        @test filterByExpr(counts; design=reshape(r("covariate"), :, 1)) == r("covariate_keep")
        @test filterByExpr(counts; min_sample_size=2.5, min_count=5) == r("min_sample_size")
        for p in ("stringent", "moderate", "lenient")
            @test filterByExpr(counts; group, preset=p) == r("preset_$p")
        end
        @test_logs (:info, r"Using lenient settings") filterByExpr(counts; group, preset="lenient", min_count=3)
        @test_throws ArgumentError filterByExpr(counts; group, preset="loose")
    end

    @testset "sparse data" begin
        @test filterByExpr(sparse; group=sgroup) == r("sparse_keep")
        @test filterByExpr(sparse; group=sgroup, preset=:lenient) == r("sparse_lenient")
        @test filterByExpr(sparse; group=sgroup, large_n=2, min_prop=0.5, min_count=3) == r("sparse_large_n")
        lib = vec(sum(sparse; dims=1)) .* 1.5
        @test filterByExpr(sparse; group=sgroup, lib_size=lib) == r("sparse_lib")
    end
end
