# SPDX-License-Identifier: GPL-2.0-or-later
#
# The numbers behind the plots against test/reference/cases/plots.R

let case = "plots"
    r(name) = ref(case, name)
    counts = ref("ql", "counts")
    group = ref("ql", "group")
    y = DGEList(counts; group, norm_factors=r("norm_factors"))
    Xm, Xn = EdgeR.group_design(group)
    design = DataFrame(Xm, Xn)
    tol = (rtol=1e-12, atol=1e-13)
    chain = (rtol=1e-6, atol=1e-10)          # downstream of estimateDisp / glmQLFit's own dispersion

    # Eigenvector signs are arbitrary: the sign LAPACK's MRRR solver gives a
    # vector can flip with last-bit rounding differences (OpenBLAS kernels),
    # so vectors and coordinates are compared up to sign
    unflip(a::AbstractVector, e) = a .* sign(sum(a .* e))
    unflip(a::AbstractMatrix, e) = reduce(hcat, [unflip(a[:, j], e[:, j]) for j in axes(a, 2)])

    @testset "plotMDS" begin
        function check_mds(name, m)
            @test close_to_ref(m.eigen_values, r("$(name)_values"); rtol=1e-12, atol=1e-12)
            @test close_to_ref(m.var_explained, r("$(name)_var"); rtol=1e-12, atol=1e-13)
            @test close_to_ref(m.distance_matrix_squared, r("$(name)_dd"); rtol=1e-12, atol=1e-12)
            @test close_to_ref(unflip(m.x, r("$(name)_x")), r("$(name)_x"); tol...)
            @test close_to_ref(unflip(m.y, r("$(name)_y")), r("$(name)_y"); tol...)
            # eigenvectors of the distinct, clearly positive eigenvalues
            k = findall(>(1e-8 * m.eigen_values[1]), m.eigen_values)
            e = r("$(name)_vectors")[:, k]
            @test close_to_ref(unflip(m.eigen_vectors[:, k], e), e; tol...)
            @test m.top == only(r("$(name)_top"))
            @test m.axislabel == only(r("$(name)_axislabel"))
        end
        m = plotMDS(y)
        check_mds("mds", m)
        @test m.labels == y.colnames && m.dim_plot == (1, 2) && m.gene_selection == "pairwise"
        check_mds("mds_common", plotMDS(y; gene_selection="common", top=100))
        check_mds("mds_dim", plotMDS(y; dim_plot=(3, 2), top=50, prior_count=5))
        lc = cpm(y; log=true)
        lc[3, 2] = NaN
        lc[7, 5] = Inf
        check_mds("mds_matrix", plotMDS(lc; top=1000))
        check_mds("mds_matrix_common", plotMDS(lc; top=1000, gene_selection="common"))
        # new dimensions from an MDS object
        m32 = plotMDS(m; dim_plot=(3, 2))
        @test close_to_ref(m32.x, m.eigen_vectors[:, 3] .* sqrt(m.eigen_values[3]); rtol=1e-15)
        @test m32.y == m.eigen_vectors[:, 2] .* sqrt(m.eigen_values[2]) && m.dim_plot == (1, 2)
        @test plotMDS(m; dim_plot=[1, 2]).x == m.x
        @test_throws ArgumentError plotMDS(y; method="bcv")
        @test_throws ArgumentError plotMDS(y; dim_plot=(1, 1))
        @test_throws ArgumentError plotMDS(counts[:, 1:2])
        @test_logs (:warn, r"dimension 9 is degenerate") plotMDS(y; dim_plot=(1, 9))
    end

    @testset "plotMD" begin
        function check_md(name, md; t=tol)
            @test close_to_ref(md.x, r("$(name)_x"); t...)
            @test close_to_ref(md.y, r("$(name)_y"); na_as_nan=true, t...)
            @test md.main == only(r("$(name)_main"))
            if has_ref(case, "$(name)_status")
                @test md.status == r("$(name)_status")
            else
                @test md.status === nothing
            end
        end
        check_md("md_list", plotMD(y; column=2))
        check_md("md_list_name", plotMD(y; column="Sample7", prior_count=1))
        w = ones(size(y))
        w[[5, 9, 40], 3] .= 0
        w[11, 3] = NaN
        yw = copy(y)
        yw.weights = w
        md = plotMD(yw; column=3)
        check_md("md_list_w", md)
        @test md.xlab == "Average log CPM (this sample and others)" && md.ylab == "log-ratio (this sample vs others)"
        fit = glmFit(y; design, dispersion=0.1)
        fitw = copy(fit)
        fitw.weights = w
        check_md("md_glm", plotMD(fitw))
        check_md("md_glm_coef", plotMD(fitw; coef=2, zero_weights=true))
        check_md("md_lrt", plotMD(glmLRT(fit; coef=2)))
        check_md("md_lrt_f", plotMD(glmLRT(fit; coef=2:3); contrast=2, p_value=0.01))
        @test_throws ArgumentError plotMD(glmLRT(fit; coef=2:3); contrast=3)
        yg = copy(y)
        yg.genes = DataFrame(Status=fill("gene", size(y, 1)))
        @test plotMD(yg).status == fill("gene", size(y, 1))
    end

    s = ref("plots", "sim_norm_factors")
    ys = DGEList(ref("classic", "counts"); group=ref("classic", "group"), norm_factors=s)
    ys.common_dispersion = only(r("sim_common"))
    ys.trended_dispersion = r("sim_trended")
    ys.tagwise_dispersion = r("sim_tagwise")
    ys.AveLogCPM = r("sim_AveLogCPM")
    et = exactTest(ys)

    @testset "plotMD of exact tests" begin
        md = plotMD(et)
        @test close_to_ref(md.x, r("md_exact_x"); tol...)
        @test close_to_ref(md.y, r("md_exact_y"); tol...)
        @test md.main == only(r("md_exact_main"))
        # edgeR's decideTests drops the direction for exact tests (PLAN.md)
        @test abs.(md.status) == r("md_exact_status") && any(<(0), md.status)
    end

    @testset "plotBCV" begin
        b = plotBCV(ys)
        @test b.A === ys.AveLogCPM
        @test b.tagwise == sqrt.(ys.tagwise_dispersion) && b.trended == sqrt.(ys.trended_dispersion)
        @test b.common == sqrt(ys.common_dispersion)
        ya = copy(ys)
        ya.AveLogCPM = nothing
        ya.tagwise_dispersion = nothing
        b = plotBCV(ya)
        @test close_to_ref(b.A, r("bcv_A"); rtol=RTOL_ITER)
        @test b.tagwise === nothing
        ya.trended_dispersion = nothing
        ya.common_dispersion = nothing
        @test_throws ArgumentError plotBCV(ya)
    end

    @testset "plotQLDisp" begin
        yq = estimateDisp(y; design)
        for (name, fit) in (("qld", glmQLFit(yq; design)), ("qld_legacy", glmQLFit(yq; design, legacy=true)))
            q = plotQLDisp(fit)
            @test close_to_ref(q.x, r("$(name)_x"); chain...)
            @test close_to_ref(q.y, r("$(name)_y"); chain...)
            @test q.squeezed == fit.s2_post .^ 0.25 || q.squeezed ≈ fit.s2_post .^ 0.25
            @test q.trend ≈ fit.s2_prior .^ 0.25
        end
        fq = glmQLFit(yq; design)
        fq.AveLogCPM = nothing
        @test close_to_ref(plotQLDisp(fq).x, r("qld_noave_x"); chain...)
        @test_throws ArgumentError plotQLDisp(glmFit(y; design, dispersion=0.1))
    end

    @testset "maPlot and plotSmear" begin
        function check_ma(name, m)
            @test close_to_ref(m.A, r("$(name)_A"); tol...)
            @test close_to_ref(m.M, r("$(name)_M"); tol...)
            @test m.w == r("$(name)_w") && m.v == r("$(name)_v")
        end
        lib = ys.samples.lib_size .* ys.samples.norm_factors
        g = String.(ys.samples.group)
        ave(k) = [1e6 * EdgeR.rmean(ys.counts[i, g.==k] ./ lib[g.==k]) for i in axes(ys.counts, 1)]
        xa, xb = ave("A"), ave("B")
        m = maPlot(xa, xb; smearWidth=0.5, lowess=true, jitter=r("ma_u"))
        check_ma("ma", m)
        @test close_to_ref(m.lowess.x, r("ma_lowess_x"); tol...)
        @test close_to_ref(m.lowess.y, r("ma_lowess_y"); tol...)
        check_ma("ma_norm", maPlot(xa, xb; normalize=true, jitter=r("ma_norm_u")))
        la = [-30, -26, 2, 5, 8, 3, 1, 4, 6, 7]
        lf = [-4, 6, 1, -2, 0.5, 25, -0.2, 0.3, 1.5, -1]
        check_ma("ma_given", maPlot(nothing, nothing; logAbundance=la, logFC=lf, smearWidth=2, jitter=r("ma_given_u")))
        sm = plotSmear(ys; pair=["B", "A"], de_tags=ys.rownames[[3, 1, 8]], smearWidth=0.7, jitter=r("smear_u"))
        check_ma("smear", sm)
        @test sm.de_tags == [3, 1, 8] && sm.ylab == "logFC : A-B"
        se = plotSmear(et; de_tags=["2", "nope", "5"])
        check_ma("smear_exact", se)
        @test se.de_tags == [2, 5] && !any(se.w)
        # Julia's random numbers when no jitter is given
        u = maPlot(xa, xb; rng=Random.MersenneTwister(3))
        @test u.w == m.w && all(u.A[u.w] .< minimum(u.A[.!u.w]))
        @test_throws ArgumentError plotSmear(ys; pair=["A", "Z"])
        @test_throws DimensionMismatch maPlot(xa, xb; jitter=[0.5])
    end

    sp = "splice"
    ysp = DGEList(ref(sp, "counts"); group=ref(sp, "group"), genes=DataFrame(ref(sp, "genes")),
                  norm_factors=ref(sp, "norm_factors"))
    ysp.tagwise_dispersion = ref(sp, "tagwise")
    ysp.trended_dispersion = ref(sp, "trended")
    ysp.common_dispersion = only(ref(sp, "common"))
    ysp.AveLogCPM = ref(sp, "AveLogCPM")
    dsp = DataFrame(EdgeR.group_design(ref(sp, "group"))...)

    function check_splice(name, p; t=tol)
        @test close_to_ref(p.y, r("$(name)_y"); t...)
        @test p.main == only(r("$(name)_main"))
        @test p.ylab == only(r("$(name)_ylab"))
        @test p.xlab == (has_ref(case, "$(name)_mtext") ? only(r("$(name)_mtext")) : only(r("$(name)_xlab")))
        if has_ref(case, "$(name)_marked")
            @test p.marked == r("$(name)_marked")
            @test close_to_ref(p.cex, r("$(name)_cex"); t...)
        else
            @test isempty(p.marked)
        end
    end

    @testset "plotSpliceDGE" begin
        ds = diffSpliceDGE(glmFit(ysp; design=dsp); coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        p = plotSpliceDGE(ds)
        check_splice("sdge_1", p)
        @test p.exon_id == string.(ds.genes.ExonID[p.exons])
        check_splice("sdge_3", plotSpliceDGE(ds; rank=3, FDR=0.5))
        check_splice("sdge_id", plotSpliceDGE(ds; geneid=only(r("sdge_id_gene")), FDR=0.9))
        ds0 = diffSpliceDGE(glmFit(ysp; design=dsp); coef=2, geneid="GeneID", verbose=false)
        p0 = plotSpliceDGE(ds0; rank=2)
        check_splice("sdge_noexon", p0)
        @test p0.exon_id === nothing
        @test_throws ArgumentError plotSpliceDGE(ds; geneid="nope")
    end

    @testset "plotSplice" begin
        dn = diffSplice(glmQLFit(ysp; design=dsp); coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        check_splice("splice_1", plotSplice(dn); t=chain)
        check_splice("splice_4", plotSplice(dn; rank=4, FDR=0.5); t=chain)
        check_splice("splice_id", plotSplice(dn; geneid=only(r("splice_id_gene")), FDR=1, xlab="Feature"); t=chain)
    end
end
