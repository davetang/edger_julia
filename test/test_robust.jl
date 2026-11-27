# SPDX-License-Identifier: GPL-2.0-or-later
#
# limma's robust estimators, contrastAsCoef, zscoreT, estimateDisp(robust)
# and the R numerics behind them, against test/reference/cases/robust.R

let case = "robust"
    r(name) = ref(case, name)
    E = EdgeR

    @testset "distribution functions" begin
        g = r("pf_grid")
        # R's own log-scale tails are good to ~4e-11 far out (checked in
        # BigFloat), hence the looser tolerance there
        @test close_to_ref(E.rpf.(g.x, g.d1, g.d2; lower_tail=false), r("pf_upper"); rtol=1e-12)
        @test close_to_ref(E.rpf.(g.x, g.d1, g.d2), r("pf_lower"); rtol=1e-12)
        @test close_to_ref(E.rpf.(g.x, g.d1, g.d2; lower_tail=false, log_p=true), r("pf_logupper"); rtol=1e-10)
        @test close_to_ref(E.rpf.(g.x, g.d1, g.d2; log_p=true), r("pf_loglower"); rtol=1e-10)
        @test close_to_ref(E.rdf.(g.x, g.d1, g.d2), r("df_density"); rtol=1e-12)
        h = r("qf_grid")
        # SpecialFunctions' inverses, not R's qbeta: agreement ~1e-13, more
        # where the quantile is ill-conditioned
        @test close_to_ref(E.rqf.(h.p, h.d1, h.d2; lower_tail=false), r("qf_upper"); rtol=1e-10)
        @test close_to_ref(E.rqf.(h.p, h.d1, h.d2), r("qf_lower"); rtol=1e-10, atol=1e-300)
        @test close_to_ref(E.rqf.(log.(h.p), h.d1, h.d2; lower_tail=false, log_p=true), r("qf_logupper"); rtol=1e-10)
        z = r("z")
        @test E.rpnorm.(z) == r("pnorm")                       # R's algorithm: bit for bit
        @test E.rpnorm.(z; lower_tail=false) == r("pnorm_upper")
        @test E.rpnorm.(z; log_p=true) == r("pnorm_log")
        @test E.rdnorm.(z) == r("dnorm")
        pp = r("pp")
        @test close_to_ref(E.rqnorm.(pp), r("qnorm"); rtol=1e-15)
        @test close_to_ref(E.rqnorm.(pp; lower_tail=false), r("qnorm_upper"); rtol=1e-15)
        @test close_to_ref(E.rqnorm.(log.(pp); lower_tail=false, log_p=true), r("qnorm_log"); rtol=1e-14)
        t = r("pt_grid")
        @test close_to_ref(E.rpt.(t.t, t.df; lower_tail=false), r("pt_upper"); rtol=1e-12)
        @test close_to_ref(E.rpt.(t.t, t.df; lower_tail=false, log_p=true), r("pt_logupper"); rtol=1e-12)
        c = r("qchisq_grid")
        @test close_to_ref(E.rqchisq.(c.p, c.df), r("qchisq_lower"); rtol=1e-12)
        @test close_to_ref(E.rqchisq.(c.p, c.df; lower_tail=false), r("qchisq_upper"); rtol=1e-12)
    end

    @testset "lowess and loessFit" begin
        lx, ly = r("lx"), r("ly")
        @test E.lowess(lx, ly).y == r("lowess")                 # bit for bit
        @test E.lowess(lx, ly; f=0.3, iter=0).y == r("lowess_f03")
        @test E.lowess(lx[1:7], ly[1:7]; f=0.2).y == r("lowess_small")
        @test E.loessFit(ly, lx; span=0.4) == r("loessfit_unweighted")
        @test E.loessFit(ly, lx; weights=fill(2.0, 300), span=0.4) == r("loessfit_equal")
    end

    @testset "uniroot and Gaussian quadrature" begin
        u1 = E.uniroot(v -> cos(v) - v, 0, 1; tol=1e-10)
        u2 = E.uniroot(v -> log(v) + v^3 - 4, 0.01, 100; tol=1e-8)
        @test [u1.root, u1.iter, u2.root, u2.iter] == r("uniroot")
        @test_throws ArgumentError E.uniroot(v -> v^2 + 1, 0, 1)
        gq = E.gauss_quad_prob_uniform(128)
        @test close_to_ref(gq.nodes, r("gq_nodes"); rtol=1e-13, atol=1e-15)
        @test close_to_ref(gq.weights, r("gq_weights"); rtol=1e-11)
    end

    @testset "contrastAsCoef and zscoreT" begin
        X = hcat(ones(9), [Float64.(repeat(["A", "B", "C"]; inner=3) .== g) for g in ("B", "C")]...,
                 [Float64.(repeat(1:3, 3) .== b) for b in 2:3]...)
        for (name, C, first) in (("cac_vec", [0, -1, 1, 0, 0], true),
                                 ("cac_mat", [0 0; 1 -1; 0 1; 0 0.5; 0 0], true),
                                 ("cac_last", [0 0; 1 -1; 0 1; 0 0; 0 0], false),
                                 ("cac_rankdef", [0 0 1; 1 -2 0; -1 2 0; 0 0 0; 0 0 0], true))
            out = contrastAsCoef(X, C; first)
            @test close_to_ref(out.design, r("$(name)_design"); rtol=1e-13, atol=1e-14)
            @test out.coef == r("$(name)_coef")
        end
        @test_throws ArgumentError contrastAsCoef(X, zeros(5))
        zt = r("zt_grid")
        @test close_to_ref(zscoreT.(zt.x, zt.df), r("zscoreT"); rtol=1e-13, atol=1e-15)
    end

    @testset "robust F distribution fits" begin
        s2, cov = r("rb_s2"), r("rb_cov")
        df_uneq, df_zero, df_frac = r("rb_df_uneq"), r("rb_df_zero"), r("rb_df_frac")
        function check_rob(name, f)
            @test close_to_ref(f.scale, r("$(name)_scale"); rtol=RTOL_ITER)
            @test close_to_ref(f.df2, r("$(name)_df2"); rtol=RTOL_ITER)
            if has_ref(case, "$(name)_df2_shrunk")
                @test close_to_ref(f.df2_shrunk, r("$(name)_df2_shrunk"); rtol=RTOL_ITER)
            else
                @test get(f, :df2_shrunk, nothing) === nothing
            end
        end
        check_rob("ffr", fitFDistRobustly(s2, 4))
        check_rob("ffr_cov", fitFDistRobustly(s2, 4; covariate=cov))
        check_rob("ffr_uneq", fitFDistRobustly(s2, df_uneq))
        check_rob("ffr_uneq_cov", fitFDistRobustly(s2, df_uneq; covariate=cov))
        check_rob("ffr_zero_cov", fitFDistRobustly(s2, df_zero; covariate=cov))
        check_rob("ffr_chisq", fitFDistRobustly(r("rb_s2_chisq"), 4))
        check_rob("ffr_inf", fitFDistRobustly(r("rb_s2_inf"), 4))
        check_rob("ffr_wtp", fitFDistRobustly(s2, 4; winsor_tail_p=(0.1, 0.2)))
        # Maximum likelihood (optimize) at a flat optimum, as for prior_df in
        # test_dispersion.jl
        RTOL_FLAT = 1e-6
        for (name, f) in (("ffu_robust", fitFDistUnequalDF1(s2, df_frac; robust=true)),
                          ("ffu_robust_cov", fitFDistUnequalDF1(s2, df_frac; covariate=cov, robust=true)),
                          ("ffu_robust_none", fitFDistUnequalDF1(r("rb_s2_chisq"), df_frac; robust=true)))
            @test close_to_ref(f.scale, r("$(name)_scale"); rtol=RTOL_FLAT)
            @test close_to_ref(f.df2, r("$(name)_df2"); rtol=RTOL_FLAT)
            has_ref(case, "$(name)_df2_shrunk") &&
                @test close_to_ref(f.df2_shrunk, r("$(name)_df2_shrunk"); rtol=RTOL_FLAT)
        end
        for (name, f, rt) in (("sv_robust_legacy", squeezeVar(s2, df_uneq; covariate=cov, robust=true), RTOL_ITER),
                              ("sv_robust_new", squeezeVar(s2, df_frac; covariate=cov, robust=true), RTOL_FLAT))
            @test close_to_ref(f.df_prior, r("$(name)_df_prior"); rtol=rt)
            @test close_to_ref(f.var_prior, r("$(name)_var_prior"); rtol=rt)
            @test close_to_ref(f.var_post, r("$(name)_var_post"); rtol=rt)
        end
    end

    @testset "estimateDisp(robust = true)" begin
        q = ref("ql", "counts")
        group = ref("ql", "group")
        y = DGEList(q; group, norm_factors=r("ql_norm_factors"))
        design = EdgeR.group_design(group)[1]
        e = estimateDisp(y; design, robust=true)
        @test close_to_ref(e.common_dispersion, r("ed_robust_common"); rtol=RTOL_ITER)
        @test close_to_ref(e.trended_dispersion, r("ed_robust_trended"); rtol=RTOL_ITER)
        @test close_to_ref(e.tagwise_dispersion, r("ed_robust_tagwise"); rtol=RTOL_ITER)
        @test close_to_ref(e.prior_df, r("ed_robust_prior_df"); rtol=RTOL_ITER)
        @test close_to_ref(e.prior_n, r("ed_robust_prior_n"); rtol=RTOL_ITER)
        e2 = estimateDisp(y; design, robust=true, prior_df=4)
        @test close_to_ref(e2.tagwise_dispersion, r("ed_robust_fixed_tagwise"); rtol=RTOL_ITER)
        @test close_to_ref(e2.prior_df, r("ed_robust_fixed_prior_df"); rtol=RTOL_ITER)
    end
end
