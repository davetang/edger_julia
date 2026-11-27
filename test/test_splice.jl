# SPDX-License-Identifier: GPL-2.0-or-later
#
# Differential splicing against test/reference/cases/splice.R

let case = "splice"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    genes = DataFrame(r("genes"))
    y = DGEList(counts; group, genes, norm_factors=r("norm_factors"))
    y.tagwise_dispersion = r("tagwise")
    y.trended_dispersion = r("trended")
    y.common_dispersion = only(r("common"))
    y.AveLogCPM = r("AveLogCPM")           # as estimateDisp leaves it in R
    Xm, Xn = EdgeR.group_design(group)
    design = DataFrame(Xm, Xn)
    tol = (rtol=RTOL_ITER, atol=1e-10)
    # glmQLFit's own NB dispersion is a flat optimum (see test_ql.jl)
    chain = (rtol=1e-6, atol=1e-10)
    table_eq(a, e; t=tol) = check_table(a, e; t...)

    function check_dsdge(name, ds; t=tol)
        @test close_to_ref(ds.coefficients, r("$(name)_coefficients"); t...)
        @test close_to_ref(ds.exon_p_value, r("$(name)_exon_p"); t...)
        @test close_to_ref(ds.gene_p_value, r("$(name)_gene_p"); t...)
        @test close_to_ref(ds.gene_Simes_p_value, r("$(name)_simes"); t...)
        @test close_to_ref(ds.exon_F === nothing ? ds.exon_LR : ds.exon_F, r("$(name)_exon_stat"); t...)
        @test close_to_ref(ds.gene_F === nothing ? ds.gene_LR : ds.gene_F, r("$(name)_gene_stat"); t...)
        has_ref(case, "$(name)_gene_df_prior") && @test close_to_ref(ds.gene_df_prior, r("$(name)_gene_df_prior"); t...)
        @test table_eq(ds.genes, r("$(name)_genes"))
        @test table_eq(ds.gene_genes, r("$(name)_gene_genes"))
        @test [ds.comparison] == r("$(name)_comparison")
    end

    fit = glmFit(y; design)
    fitq = glmQLFit(y; design)
    fitl = glmQLFit(y; design, legacy=true)

    @testset "diffSpliceDGE" begin
        ds = diffSpliceDGE(fit; coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        check_dsdge("lrt", ds)
        for test in ("Simes", "gene", "exon")
            @test table_eq(topSpliceDGE(ds; test, number=15), r("lrt_top_$test"))
        end
        dsq = diffSpliceDGE(fitq; coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        check_dsdge("ql", dsq; t=chain)
        @test table_eq(topSpliceDGE(dsq; test="gene", number=15), r("ql_top_gene"); t=chain)
        check_dsdge("ql_contrast", diffSpliceDGE(fitq; contrast=[0, -1, 1], geneid="GeneID", verbose=false); t=chain)
        check_dsdge("legacy", diffSpliceDGE(fitl; coef=3, geneid="GeneID", exonid="ExonID", verbose=false))
        check_dsdge("vector_ids", diffSpliceDGE(fit; coef=2, geneid=genes.GeneID, verbose=false))
        @test_throws ArgumentError diffSpliceDGE(fit; coef="nope", geneid="GeneID", verbose=false)
    end

    function check_ds(name, d; t=chain)
        @test close_to_ref(d.coefficients, r("$(name)_coefficients"); t...)
        @test close_to_ref(d.t, r("$(name)_t"); t...)
        @test close_to_ref(d.p_value, r("$(name)_p"); t...)
        @test close_to_ref(d.gene_F, r("$(name)_gene_F"); t...)
        @test close_to_ref(d.gene_F_p_value, r("$(name)_gene_F_p"); t...)
        @test close_to_ref(d.gene_simes_p_value, r("$(name)_simes"); t...)
        @test close_to_ref(d.gene_bonferroni_p_value, r("$(name)_bonferroni"); t...)
        @test close_to_ref(d.gene_df_prior, r("$(name)_gene_df_prior"); t...)
        @test close_to_ref(d.gene_s2_post, r("$(name)_gene_s2_post"); t...)
        @test [d.comparison] == r("$(name)_comparison")
    end

    @testset "diffSplice" begin
        dsn = diffSplice(fitq; coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        check_ds("new", dsn)
        for test in ("F", "simes", "t")
            @test table_eq(topSplice(dsn; test, number=15), r("new_top_$test"); t=chain)
        end
        @test table_eq(topSplice(dsn; test="F", number=15, sort_by="NExons"), r("new_top_nexons"); t=chain)
        check_ds("new_approx", diffSplice(fitq; coef=3, geneid="GeneID", exonid="ExonID", nexons_approx=3, verbose=false))
        check_ds("new_contrast", diffSplice(fitq; contrast=[0, -1, 1], geneid="GeneID", exonid="ExonID", verbose=false))
        check_ds("new_legacy", diffSplice(fitl; coef=2, geneid="GeneID", exonid="ExonID", verbose=false); t=tol)
        designB = DataFrame(r("designB"), ["(Intercept)", "groupB", "groupC", "batch2", "batch3"])
        fitB = glmQLFit(y; design=designB)
        check_ds("new_batch", diffSplice(fitB; coef=2, geneid="GeneID", exonid="ExonID", verbose=false))
        @test_throws ArgumentError diffSplice(fit; geneid="GeneID", verbose=false)     # not a QL fit
    end
end
