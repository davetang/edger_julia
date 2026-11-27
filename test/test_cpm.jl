# SPDX-License-Identifier: GPL-2.0-or-later
#
# cpm, rpkm, addPriorCount, aveLogCPM and mglmOneGroup against
# test/reference/cases/cpm.R

let case = "cpm"
    counts = ref(case, "counts")
    group = ref(case, "group")
    lib = ref(case, "lib")
    nf = ref(case, "nf")
    offset_mat = ref(case, "offset_mat")
    prior_vec = ref(case, "prior_vec")
    gene_length = ref(case, "gene_length")
    disp_vec = ref(case, "disp_vec")
    weights_mat = ref(case, "weights_mat")
    r(name) = ref(case, name)

    @testset "cpm" begin
        @test close_to_ref(cpm(counts), r("cpm_raw"))
        @test close_to_ref(cpm(counts; log=true), r("cpm_log"))
        @test close_to_ref(cpm(counts; log=true, prior_count=0.5), r("cpm_log_prior_half"))
        @test close_to_ref(cpm(counts; log=true, prior_count=0), r("cpm_log_prior_zero"))
        @test close_to_ref(cpm(counts; log=true, prior_count=prior_vec), r("cpm_log_prior_vec"))
        @test close_to_ref(cpm(counts; lib_size=lib), r("cpm_lib"))
        @test close_to_ref(cpm(counts; lib_size=lib, log=true), r("cpm_log_lib"))
        @test close_to_ref(cpm(counts; offset=log.(lib)), r("cpm_offset_vec"))
        @test close_to_ref(cpm(counts; offset=offset_mat, log=true), r("cpm_log_offset_mat"))

        y = DGEList(counts; group, norm_factors=nf)
        @test close_to_ref(cpm(y), r("cpm_dge"))
        @test close_to_ref(cpm(y; log=true), r("cpm_dge_log"))
        @test close_to_ref(cpm(y; normalized_lib_sizes=false), r("cpm_dge_unnormalized"))
        yo = copy(y)
        yo.offset = offset_mat
        @test close_to_ref(cpm(yo; log=true), r("cpm_dge_offset_log"))

        @test_throws ArgumentError cpm([1 -1; 2 3])
        @test_throws ArgumentError cpm([0 1; 0 2])               # zero library size
        @test_throws DimensionMismatch cpm(counts; offset=[1.0, 2.0])
        @test_logs (:warn, r"lib_size is ignored") cpm(counts; lib_size=lib, offset=log.(lib))
        @test size(cpm(zeros(0, 3))) == (0, 3)
    end

    @testset "rpkm" begin
        @test close_to_ref(rpkm(counts; gene_length), r("rpkm"))
        @test close_to_ref(rpkm(counts; gene_length, log=true), r("rpkm_log"))
        yg = DGEList(counts; group, norm_factors=nf, genes=DataFrame(GeneLength=gene_length))
        @test close_to_ref(rpkm(yg; log=true), r("rpkm_dge_log"))
        @test close_to_ref(rpkm(yg; gene_length="GeneLength", log=true), r("rpkm_dge_log"))
        @test_throws ArgumentError rpkm(DGEList(counts))
    end

    @testset "addPriorCount" begin
        apc = addPriorCount(counts; prior_count=2)
        @test close_to_ref(apc.y, r("apc_y"))
        @test apc.offset isa Vector
        @test close_to_ref(apc.offset, r("apc_offset"))
        apc = addPriorCount(counts; offset=offset_mat, prior_count=1)
        @test close_to_ref(apc.y, r("apc_mat_y"))
        @test close_to_ref(apc.offset, r("apc_mat_offset"))
        apc = addPriorCount(counts; lib_size=lib, prior_count=prior_vec)
        @test close_to_ref(apc.y, r("apc_vec_y"))
        @test close_to_ref(apc.offset, r("apc_vec_offset"))
    end

    @testset "aveLogCPM" begin
        y = DGEList(counts; group, norm_factors=nf)
        @test close_to_ref(aveLogCPM(counts), r("alc"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(y), r("alc_dge"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(counts; dispersion=disp_vec), r("alc_disp_vec"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(counts; weights=weights_mat, dispersion=0.2), r("alc_weights"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(counts; offset=offset_mat, prior_count=0.5), r("alc_offset_mat"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(counts; prior_count=0), r("alc_prior_zero"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(counts; dispersion=0), r("alc_poisson"); rtol=RTOL_ITER)
        @test close_to_ref(aveLogCPM(zeros(3, 4)), r("alc_all_zero"))
        @test aveLogCPM(zeros(0, 4)) == Float64[]
        @test_throws ArgumentError aveLogCPM(counts; weights=0)
    end

    @testset "mglmOneGroup" begin
        off = log.(vec(sum(counts; dims=1)))
        @test close_to_ref(mglmOneGroup(counts; dispersion=0.1, offset=off), r("mog"); rtol=RTOL_ITER)
        @test close_to_ref(mglmOneGroup(counts; offset=off), r("mog_poisson"); rtol=RTOL_ITER)
        @test close_to_ref(mglmOneGroup(counts; dispersion=collect(range(0.01, 0.5; length=size(counts, 1))),
                                        offset=offset_mat, weights=weights_mat),
                           r("mog_matrix_args"); rtol=RTOL_ITER)
        # From a poor start some genes do not converge; edgeR's value is then
        # undefined (see PLAN.md, Deviations), so compare converged genes only,
        # and check both sides agree on which genes failed.
        conv = r("mog_start_converged")
        @test count(!, conv) > 0
        nc = size(counts, 2)
        jconv = [EdgeR.glm_one_group(Float64.(counts[i, :]), off, fill(0.1, nc), ones(nc), 50, 1e-10, -8.0)[2]
                 for i in axes(counts, 1)]
        @test jconv == conv
        @test close_to_ref(mglmOneGroup(counts; dispersion=0.1, offset=off, coef_start=-8)[conv],
                           r("mog_start")[conv]; rtol=RTOL_ITER)
        @test_logs (:warn, r"max iterations exceeded") mglmOneGroup(counts; dispersion=0.1, offset=off, maxit=1, verbose=true)
    end
end
