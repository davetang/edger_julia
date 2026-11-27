# SPDX-License-Identifier: GPL-2.0-or-later
#
# Dispersion estimation and its building blocks against
# test/reference/cases/dispersion.R

let case = "dispersion"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    sparse = r("sparse_counts")
    X2 = hcat(ones(6), Float64.(group .== "B"))
    X3 = r("X3")
    x = r("sm_x")
    Y = r("sm_y")
    lw = r("sm_w")
    theta = r("mi_theta")
    it = (rtol=RTOL_ITER, atol=1e-10)
    RTOL_FLAT = 1e-6      # optima of flat likelihoods; see "prior df with R's exact inputs"

    @testset "maximizeInterpolant" begin
        @test close_to_ref(maximizeInterpolant(theta, r("mi_loglik")), r("mi"); rtol=1e-12, atol=1e-13)
        @test_throws ArgumentError maximizeInterpolant(reverse(theta), r("mi_loglik"))
    end

    @testset "adjustedProfileLik" begin
        y20 = counts[1:60, :]
        off = repeat(log.(vec(sum(counts; dims=1)))', 60, 1)
        w = r("w")
        @test close_to_ref(adjustedProfileLik(0.1, y20, X2, off), r("apl_oneway"); it...)
        @test close_to_ref(adjustedProfileLik(collect(range(0.01, 0.5; length=60)), y20, X3, off), r("apl_lev"); it...)
        @test close_to_ref(adjustedProfileLik(0.1, y20, X3, off; weights=w), r("apl_weighted"); it...)
        @test close_to_ref(adjustedProfileLik(0.1, y20, X3, off; adjust=false), r("apl_noadjust"); it...)
        a = adjustedProfileLik(0.2, y20, X3, off; get_coef=true)
        @test close_to_ref(a.apl, r("apl_coef_apl"); it...)
        @test close_to_ref(a.beta, r("apl_coef_beta"); it..., na_as_nan=true)
        @test close_to_ref(adjustedProfileLik(0.3, y20, X3, off; start=a.beta), r("apl_start"); it...)
    end

    @testset "smoothers" begin
        for deg in 0:3
            @test close_to_ref(locfitByCol(Y, x; span=0.4, degree=deg), r("locfit_deg$deg"); rtol=1e-10, atol=1e-12)
        end
        @test close_to_ref(locfitByCol(Y, x; weights=lw, span=0.3, degree=1), r("locfit_weighted"); rtol=1e-10, atol=1e-12)
        @test close_to_ref(locfitByCol(Y, x; span=1.2), r("locfit_span1"); rtol=1e-10, atol=1e-12)
        lo = loessByCol(Y, x; span=0.3)
        @test close_to_ref(lo.fitted_values, r("loess_fitted"))
        @test close_to_ref(lo.leverages, r("loess_leverages"))
        @test close_to_ref(movingAverageByCol(Y; width=11), r("movave"); atol=1e-13)
        @test close_to_ref(movingAverageByCol(Y; width=11, full_length=false), r("movave_short"); atol=1e-13)
    end

    @testset "WLEB" begin
        wl = r("wleb_loglik")
        for tm in ("locfit", "loess", "movingave", "locfit.mixed", "none")
            o = WLEB(theta, wl; prior_n=3, covariate=x, trend_method=tm, m0_out=true)
            k = replace(tm, "." => "_")
            @test close_to_ref(o.overall, r("wleb_$(k)_overall"); rtol=1e-10)
            @test close_to_ref(o.trend, r("wleb_$(k)_trend"); rtol=1e-10, atol=1e-12)
            @test close_to_ref(o.individual, r("wleb_$(k)_individual"); rtol=1e-10, atol=1e-12)
            @test close_to_ref(o.span, r("wleb_$(k)_span"))
        end
        @test close_to_ref(WLEB(theta, wl; covariate=x, legacy_span=true).span, r("wleb_legacy_span"))
    end

    @testset "residual df with exact zeros" begin
        @test EdgeR.residDF(r("zero"), X3) == r("residdf")
    end

    @testset "R and limma helpers" begin
        @test close_to_ref(EdgeR.trigammaInverse(r("tgi_x")), r("tgi"); rtol=1e-10)
        @test close_to_ref(EdgeR.logmdigamma.(r("lmdg_x")), r("lmdg"); rtol=1e-13)
        nb = EdgeR.ns(x; df=4, intercept=true)
        @test close_to_ref(nb.basis, r("ns_basis"); atol=1e-14)
        @test close_to_ref(EdgeR.predict_ns(nb, [-3, 0.5, 5, 9.7, 14]), r("ns_predict"); atol=1e-13)
        @test close_to_ref(EdgeR.ns(x; df=3).basis, r("ns_noint"); atol=1e-14)
        lf = EdgeR.lm_fit(nb.basis, Y[:, 1])
        @test close_to_ref(lf.coefficients, r("lmfit_coef"); rtol=1e-10)
        @test close_to_ref(lf.effects, r("lmfit_effects"); rtol=1e-10, atol=1e-12)
        @test close_to_ref(lf.fitted_values, r("lmfit_fitted"); rtol=1e-10)
        @test close_to_ref(EdgeR.weightedLowess(x, Y[:, 2], lw; span=0.3, iterations=1), r("wlowess"); rtol=1e-10)
        @test close_to_ref(EdgeR.loessFit(Y[:, 3], x; weights=lw, span=0.4, iterations=1), r("loessfit"); rtol=1e-10)
        @test close_to_ref(EdgeR.loessFit(Y[1:6, 3], x[1:6]; weights=lw[1:6], span=0.3), r("loessfit_small"); rtol=1e-10)
    end

    @testset "squeezeVar" begin
        s2 = r("sv_s2")
        function check_sv(name, f)
            @test close_to_ref(f.df_prior, r("$(name)_df_prior"); rtol=1e-8)
            @test close_to_ref(f.var_prior, r("$(name)_var_prior"); rtol=1e-8)
            @test close_to_ref(f.var_post, r("$(name)_var_post"); rtol=1e-8)
        end
        check_sv("sv_eq", squeezeVar(s2, fill(4, 150)))
        check_sv("sv_eq_cov", squeezeVar(s2, fill(4, 150); covariate=x))
        check_sv("sv_zero_cov", squeezeVar(s2, r("sv_df_zero"); covariate=x))
        check_sv("sv_uneq", squeezeVar(s2, r("sv_df_uneq")))
        check_sv("sv_uneq_cov", squeezeVar(s2, r("sv_df_uneq"); covariate=x))
        @test_throws ArgumentError squeezeVar(s2, fill(4, 150); robust=true)
    end

    @testset "prior df with R's exact inputs" begin
        # The objective agrees with R's to ~2e-12 absolute (of ~600) and the
        # lowess trend to 3e-13, yet the optimum moves by 8e-10 in par and
        # so by 4e-7 in df = 2 par / (1 - par), with par = 0.9978.
        f = squeezeVar(r("pd_s2"), r("pd_df"); covariate=r("pd_cov"))
        @test close_to_ref(f.df_prior, r("pd_df_prior"); rtol=RTOL_FLAT)
    end

    function check_ed(name, y; tagwise=true)
        @test close_to_ref(y.common_dispersion, r("$(name)_common"); rtol=RTOL_ITER)
        has_ref(case, "$(name)_trended") && @test close_to_ref(y.trended_dispersion, r("$(name)_trended"); rtol=RTOL_ITER)
        if tagwise
            @test close_to_ref(y.tagwise_dispersion, r("$(name)_tagwise"); rtol=RTOL_ITER)
            # prior_df is the optimum of a very flat likelihood (optimize()
            # in fitFDistUnequalDF1): differences of ~1e-12 in the objective,
            # from lgamma/log rounding, move it by ~1e-7 relative. See the
            # "prior df with R's exact inputs" test below.
            @test close_to_ref(y.prior_df, r("$(name)_prior_df"); rtol=RTOL_FLAT)
            has_ref(case, "$(name)_span") && @test close_to_ref(y.span, r("$(name)_span"))
        end
    end

    y = DGEList(counts; group, norm_factors=r("norm_factors"))
    @testset "estimateDisp" begin
        ed = estimateDisp(y; design=X2)
        check_ed("ed", ed)
        @test close_to_ref(ed.AveLogCPM, r("ed_AveLogCPM"); rtol=RTOL_ITER)
        @test ed.trend_method == "locfit"
        for tm in ("loess", "movingave", "locfit.mixed")
            check_ed("ed_" * replace(tm, "." => "_"), estimateDisp(y; design=X2, trend_method=tm))
        end
        check_ed("ed_none", estimateDisp(y; design=X2, trend_method="none", min_row_sum=0))
        check_ed("ed_priordf", estimateDisp(y; design=X2, prior_df=5))
        check_ed("ed_notagwise", estimateDisp(y; design=X2, tagwise=false); tagwise=false)
        check_ed("ed_grid", estimateDisp(y; design=X2, grid_length=31, grid_range=(-8, 6), span=0.5))
        check_ed("ed_legacy", estimateDisp(y; design=X2, legacy_span=true))
        check_ed("ed_cov", estimateDisp(y; design=X3))
        yw = copy(y)
        yw.weights = r("weights200")
        check_ed("ed_weighted", estimateDisp(yw; design=X2))
        yo = copy(y)
        yo.offset = r("offset200")
        check_ed("ed_offset", estimateDisp(yo; design=X2))

        ys = DGEList(sparse; group=r("sparse_group"), norm_factors=r("sparse_norm_factors"))
        Xs = hcat(ones(8), Float64.(r("sparse_group") .== "trt"))
        check_ed("eds", estimateDisp(ys; design=Xs))
        check_ed("eds3", estimateDisp(ys; design=EdgeR.group_design(r("group3"))[1]))
        check_ed("eds_loess", estimateDisp(ys; design=Xs, trend_method="loess"))

        # edgeR fails here ("non-conformable arrays"); the port does not
        @test estimateDisp(y; design=X2, trend_method="none").tagwise_dispersion isa Vector
        @test_throws ArgumentError estimateDisp(y)              # classic mode not ported yet
        @test_throws ArgumentError estimateDisp(y; design=X2, robust=true)
    end

    @testset "estimateGLMCommonDisp and estimateGLMTagwiseDisp" begin
        yc = estimateGLMCommonDisp(y; design=X2)
        @test close_to_ref(yc.common_dispersion, r("glmcommon"); rtol=RTOL_ITER)
        @test close_to_ref(yc.AveLogCPM, r("glmcommon_AveLogCPM"); rtol=RTOL_ITER)
        @test close_to_ref(estimateGLMCommonDisp(y; design=X3).common_dispersion, r("glmcommon_cov"); rtol=RTOL_ITER)
        @test close_to_ref(estimateGLMCommonDisp(y; design=X2, subset=50).common_dispersion, r("glmcommon_subset"); rtol=RTOL_ITER)
        ys = DGEList(sparse; group=r("sparse_group"), norm_factors=r("sparse_norm_factors"))
        Xs = hcat(ones(8), Float64.(r("sparse_group") .== "trt"))
        ysc = estimateGLMCommonDisp(ys; design=Xs)
        @test close_to_ref(ysc.common_dispersion, r("glmcommon_sparse"); rtol=RTOL_ITER)

        yt = estimateGLMTagwiseDisp(yc; design=X2)
        @test close_to_ref(yt.tagwise_dispersion, r("glmtagwise"); rtol=RTOL_ITER)
        @test close_to_ref(yt.span, r("glmtagwise_span"))
        yc2 = copy(yc)
        yc2.trended_dispersion = r("trended_input")
        @test close_to_ref(estimateGLMTagwiseDisp(yc2; design=X2).tagwise_dispersion, r("glmtagwise_trend"); rtol=RTOL_ITER)
        @test close_to_ref(estimateGLMTagwiseDisp(yc; design=X3, prior_df=3).tagwise_dispersion, r("glmtagwise_prior"); rtol=RTOL_ITER)
        @test close_to_ref(estimateGLMTagwiseDisp(ysc; design=Xs).tagwise_dispersion, r("glmtagwise_sparse"); rtol=RTOL_ITER)
        @test_throws ArgumentError estimateGLMTagwiseDisp(y)
    end
end
