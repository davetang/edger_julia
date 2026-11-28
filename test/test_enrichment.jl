# SPDX-License-Identifier: GPL-2.0-or-later
#
# kegga, goana, topKEGG, topGO and the hypergeometric distribution against
# test/reference/cases/enrichment.R

let case = "enrichment"
    r(name) = ref(case, name)
    E = EdgeR

    @testset "phyper and dhyper" begin
        q, m, n, k = r("hq"), r("hm"), r("hn"), r("hk")
        for lt in (true, false), lg in (true, false)
            @test close_to_ref(E.rphyper.(q, m, n, k; lower_tail=lt, log_p=lg), r("phyper_$(uppercase(string(lt)))_$(uppercase(string(lg)))");
                               rtol=1e-14, atol=1e-300)
        end
        @test close_to_ref(E.rdhyper.(floor.(q), m, n, k), r("dhyper"); rtol=1e-14)
        @test close_to_ref(E.rdhyper.(floor.(q), m, n, k; log_p=true), r("dhyper_log"); rtol=1e-14)
    end

    counts = ref("ql", "counts")
    group = ref("ql", "group")
    gn = ["g$i" for i in 1:size(counts, 1)]
    y = DGEList(counts; group, norm_factors=ref("geneset", "norm_factors"), rownames=gn)
    y.common_dispersion = only(ref("geneset", "common"))
    y.trended_dispersion = ref("geneset", "trended")
    y.tagwise_dispersion = ref("geneset", "tagwise")
    y.AveLogCPM = ref("geneset", "AveLogCPM")
    design = DataFrame([Float64.(group .== g) for g in ("A", "B", "C")], ["A", "B", "C"])
    fit = glmFit(y; design)
    lrt = glmLRT(fit; contrast=[-1, 1, 0])
    gp = DataFrame(r("gene_pathway"))
    pn = DataFrame(r("pathway_names"))
    tol = (rtol=1e-12, atol=1e-300)

    @testset "kegga and topKEGG" begin
        @test sort(collect(skipmissing(lrt.table.rownames[(EdgeR.p_adjust(lrt.table.PValue; method="BH") .< 0.05) .&
                                                         (lrt.table.logFC .> 0)]))) == sort(r("de_up"))
        k1 = kegga(lrt; gene_pathway=gp, pathway_names=pn)
        @test check_table(k1, r("kegga_lrt"); tol...)
        @test check_table(kegga(lrt; gene_pathway=gp, pathway_names=pn, restrict_universe=true, FDR=0.1),
                          r("kegga_lrt_restrict"); tol...)
        @test check_table(kegga(glmLRT(fit; contrast=hcat([-1, 1, 0], [-1, 0, 1])); gene_pathway=gp, pathway_names=pn),
                          r("kegga_f"); tol...)
        yc = with_logger(() -> estimateDisp(y), NullLogger())
        @test check_table(kegga(exactTest(yc; pair=("A", "C")); gene_pathway=gp, pathway_names=pn), r("kegga_exact"); tol...)
        k2 = kegga((First=gn[1:30], Second=gn[100:160]); universe=gn, gene_pathway=gp, pathway_names=pn)
        @test check_table(k2, r("kegga_lists"); tol...)
        @test check_table(kegga(gn[1:40]; gene_pathway=gp, pathway_names=pn), r("kegga_one"); tol...)
        @test check_table(topKEGG(k1), r("top_kegg"); tol...)
        @test check_table(topKEGG(k1; sort="up", number=5, truncate_path=8), r("top_kegg_up"); tol...)
        @test check_table(topKEGG(k2; p_value=0.5), r("top_kegg_p"); tol...)
        @test (@test_logs (:info, "No DE genes") kegga(lrt; gene_pathway=gp, pathway_names=pn, FDR=1e-30)) == DataFrame()
    end

    # BiasedUrn computes Wallenius' distribution to a precision of 1e-7 (its
    # default) and gives 0 for smaller tails; here it is computed to near
    # double precision
    biased = (rtol=1e-6, atol=1e-7)
    @testset "Wallenius' distribution and the trend correction" begin
        x, m1, m2, n, o = Int.(r("wx")), Int.(r("wm1")), Int.(r("wm2")), Int.(r("wn")), r("wo")
        @test close_to_ref(exp.(E._wnc_logpmf.(x, m1, m2, n, o)), r("dwnc"); biased...)
        @test close_to_ref(E._wnc_upper.(x, m1, m2, n, o), r("pwnc_upper"); biased...)
        # odds 1 is the central hypergeometric distribution; probabilities sum to 1
        @test exp(E._wnc_logpmf(3, 10, 20, 8, 1.0)) ≈ E.rdhyper(3, 10, 20, 8) rtol = 1e-13
        @test sum(exp(E._wnc_logpmf(k, 60, 940, 50, 3.7)) for k in 0:50) ≈ 1 rtol = 1e-13
        @test E._wnc_upper(4, 10, 20, 8, 2.5) ≈ sum(exp(E._wnc_logpmf(k, 10, 20, 8, 2.5)) for k in 4:8) rtol = 1e-13
        @test close_to_ref(tricubeMovingAverage([0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1, 1, 0]; span=0.4), r("tma"); rtol=1e-14)
        glen = r("gene_length")
        isde = EdgeR.p_adjust(lrt.table.PValue; method="BH") .< 0.05
        @test close_to_ref(goanaTrend(isde, glen), r("goana_trend"); rtol=1e-13)
        @test check_table(kegga(lrt; gene_pathway=gp, pathway_names=pn, trend=true), r("kegga_trend"); biased...)
        @test check_table(kegga(lrt; gene_pathway=gp, pathway_names=pn, trend=glen), r("kegga_length"); biased...)
        np = goanaTrend(in(Set(gn[1:30])).(gn), glen)
        @test check_table(kegga((First=gn[1:30],); universe=gn, gene_pathway=gp, pathway_names=pn, null_prob=np),
                          r("kegga_nullprob"); biased...)
        @test_throws ArgumentError kegga(lrt; gene_pathway=gp, pathway_names=pn, trend=true, covariate=glen)
    end

    @testset "goana and topGO (the same test, GO annotation as a table)" begin
        keep = .!ismissing.(gp.GeneID)
        ont = [parse(Int, last(p, 2)) % 2 == 0 ? "MF" : "BP" for p in gp.PathwayID[keep]]
        gene_go = DataFrame(GeneID=gp.GeneID[keep], GOID=gp.PathwayID[keep], Ontology=ont)
        go_terms = DataFrame(GOID=pn.PathwayID, Term=pn.Description)
        g = goana(lrt; gene_go, go_terms)
        k = kegga(lrt; gene_pathway=gp, pathway_names=pn, restrict_universe=true)
        @test g.rownames == k.rownames && g.Term == k.Pathway
        @test g[:, [:N, :Up, :Down, :P_Up, :P_Down]] == k[:, [:N, :Up, :Down, :P_Up, :P_Down]]
        @test g.Ont == [parse(Int, last(p, 2)) % 2 == 0 ? "MF" : "BP" for p in g.rownames]
        t = topGO(g; ontology="BP", number=3)
        @test all(==("BP"), t.Ont) && nrow(t) == 3 && issorted(min.(t.P_Up, t.P_Down))
        @test names(goana(gn[1:40]; gene_go))[2:4] == ["Term", "Ont", "N"]
    end

    @testset "KEGG downloads (from local files)" begin
        mktempdir() do tmp
            mkpath(joinpath(tmp, "link", "pathway"))
            mkpath(joinpath(tmp, "list", "pathway"))
            write(joinpath(tmp, "link", "pathway", "hsa"), "hsa:10458\tpath:hsa04520\nhsa:10458\tpath:hsa04810\nhsa:1\tpath:hsa04520\n")
            write(joinpath(tmp, "list", "pathway", "hsa"),
                  "hsa04520\tAdherens junction - Homo sapiens (human)\nhsa04810\tRegulation of actin cytoskeleton - Homo sapiens (human)\n")
            url = "file://" * tmp
            links = getGeneKEGGLinks("hsa"; base_url=url)
            @test links == DataFrame(GeneID=["10458", "10458", "1"], PathwayID=["hsa04520", "hsa04810", "hsa04520"])
            names_ = getKEGGPathwayNames("hsa"; remove_qualifier=true, base_url=url)
            @test names_.Description == ["Adherens junction", "Regulation of actin cytoskeleton"]
        end
    end
end
