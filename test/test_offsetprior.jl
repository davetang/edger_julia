# SPDX-License-Identifier: GPL-2.0-or-later
#
# offset_prior against test/reference/cases/offsetprior.R

let case = "offsetprior"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    op = r("offset_prior")
    tol = (rtol=1e-12, atol=1e-13)
    chain = (rtol=1e-6, atol=1e-10)         # downstream of glmQLFit's own dispersion

    y = DGEList(counts; group, rownames=r("rownames"))
    y.offset_prior = op

    @testset "normalization, offsets and CPM" begin
        y1 = normLibSizes(y)
        @test close_to_ref(y1.samples.norm_factors, r("nf_tmm"); tol...)
        @test y1.offset_prior === y.offset_prior || y1.offset_prior == op
        yr = @test_logs (:info, r"ignoring offset_prior for RLE") normLibSizes(y; method="RLE")
        @test close_to_ref(yr.samples.norm_factors, r("nf_rle"); tol...)
        @test close_to_ref(getOffset(y1), r("getoffset"); tol...)
        @test close_to_ref(cpm(y1), r("cpm"); tol...)
        @test close_to_ref(cpm(y1; log=true), r("logcpm"); tol...)
        @test close_to_ref(cpm(counts; lib_size=1.1 .* y1.samples.lib_size, offset_prior=op, log=true, prior_count=1),
                           r("cpm_matrix"); tol...)
        @test close_to_ref(rpkm(y1; gene_length=r("gene_length")), r("rpkm"); tol...)
        @test_throws DimensionMismatch cpm(counts; offset_prior=op[1:5, :])
        @test (@test_logs (:warn, r"offset_prior is ignored") cpm(counts; offset=getOffset(y1), offset_prior=op)) ==
              cpm(counts; offset=getOffset(y1))
        # subsetting keeps the matching rows and columns
        @test y1[3:7, [2, 5]].offset_prior == op[3:7, [2, 5]]
        # all-zero genes: removed from the library-size matrix too (edgeR
        # misaligns them), so they do not change the factors
        yz = DGEList(vcat(counts, zeros(Int, 2, size(counts, 2))); group)
        yz.offset_prior = vcat(op, zeros(2, size(op, 2)))
        @test normLibSizes(yz).samples.norm_factors ≈ y1.samples.norm_factors rtol = 1e-14
    end

    y1 = normLibSizes(y)
    Xm, Xn = EdgeR.group_design(group)
    design = DataFrame(Xm, Xn)

    @testset "dispersions and tests" begin
        yd = estimateDisp(y1; design)
        @test close_to_ref(yd.common_dispersion, r("common"); rtol=RTOL_ITER)
        @test close_to_ref(yd.trended_dispersion, r("trended"); rtol=RTOL_ITER)
        @test close_to_ref(yd.tagwise_dispersion, r("tagwise"); rtol=1e-6)
        @test close_to_ref(yd.AveLogCPM, r("AveLogCPM"); tol...)
        yd.tagwise_dispersion = r("tagwise")
        yd.trended_dispersion = r("trended")
        yd.common_dispersion = only(r("common"))
        @test check_table(select(glmQLFTest(glmQLFit(yd; design); coef=2).table, Not(:rownames)), r("ql"); chain...)
        @test check_table(select(glmLRT(glmFit(yd; design); coef=3).table, Not(:rownames)), r("lrt");
                          cols=(LR=(atol=1e-9,),), rtol=RTOL_ITER, atol=1e-12)
    end

    @testset "renormalize_offset and sumTechReps" begin
        y2 = DGEList(counts; group, rownames=r("rownames"))
        y2.offset = op .+ log.(y2.samples.lib_size)'
        @test (@test_logs (:info, r"skipping library size") normLibSizes(y2)) === y2
        z = @test_logs (:info, r"Converting offset matrix") normLibSizes(y2; renormalize_offset=true)
        @test close_to_ref(z.samples.norm_factors, r("renorm_nf"); tol...)
        @test close_to_ref(z.offset_prior, r("renorm_offset_prior"); tol...)
        @test z.offset === nothing          # edgeR keeps it (PLAN.md)
        yb = copy(y2)
        yb.offset_prior = op
        @test_throws ArgumentError normLibSizes(yb)
        st = sumTechReps(y1; ID=["a", "a", "b", "c", "c", "c", "d", "e", "e"])
        @test close_to_ref(st.offset_prior, r("st_offset_prior"); tol...)
        @test close_to_ref(st.samples.norm_factors, r("st_nf"); tol...)
    end
end
