# SPDX-License-Identifier: GPL-2.0-or-later
#
# glmFit, mglmOneWay, mglmLevenberg and predFC against
# test/reference/cases/glm.R

let case = "glm"
    r(name) = ref(case, name)
    counts = r("counts")
    group = r("group")
    design = r("design")
    tagwise = r("tagwise")
    sparse = r("sparse_counts")
    design3 = r("design3")
    logls(x) = log.(vec(sum(x; dims=1)))

    # Compare every component R wrote for this fit
    function check_fit(prefix, fit; rtol=RTOL_ITER, atol=1e-10)
        @test close_to_ref(fit.coefficients, r("$(prefix)_coefficients"); rtol, atol, na_as_nan=true)
        has_ref(case, "$(prefix)_unshrunk") &&
            @test close_to_ref(fit.unshrunk_coefficients, r("$(prefix)_unshrunk"); rtol, atol, na_as_nan=true)
        @test close_to_ref(fit.fitted_values, r("$(prefix)_fitted"); rtol, atol)
        has_ref(case, "$(prefix)_deviance") && @test close_to_ref(fit.deviance, r("$(prefix)_deviance"); rtol, atol)
        has_ref(case, "$(prefix)_iter") && @test fit.iter == r("$(prefix)_iter")
        has_ref(case, "$(prefix)_failed") && @test fit.failed == r("$(prefix)_failed")
        has_ref(case, "$(prefix)_method") && @test fit.method == only(r("$(prefix)_method"))
    end

    @testset "DGEList, default design (one-way)" begin
        y = DGEList(counts; group, norm_factors=r("norm_factors"))
        y.common_dispersion = 0.09
        fit = glmFit(y)
        check_fit("dge", fit)
        @test fit.coef_names == r("dge_coef_names")
        @test fit.df_residual == r("dge_df_residual")
        @test close_to_ref(fit.AveLogCPM, r("dge_AveLogCPM"); rtol=RTOL_ITER)
        @test fit.samples === y.samples && fit.rownames == y.rownames
        y.common_dispersion = nothing
        @test_throws ArgumentError glmFit(y)
    end

    @testset "general design (Levenberg)" begin
        check_fit("lev", glmFit(counts; design, dispersion=tagwise, prior_count=0))
        check_fit("lev_shrunk", glmFit(counts; design, dispersion=tagwise))
        check_fit("lev_weighted", glmFit(counts; design, dispersion=r("dispmat"), offset=r("offset"), weights=r("weights")))
        check_fit("lev_start", glmFit(counts; design, dispersion=tagwise, start=r("start"), prior_count=0))
    end

    @testset "one-way layouts" begin
        d2 = hcat(ones(6), Float64.(group .== "B"))
        check_fit("oneway_weighted", glmFit(counts; design=d2, dispersion=tagwise, offset=r("offset"), weights=r("weights")))
        check_fit("three", glmFit(sparse; design=design3, dispersion=0.2))
    end

    @testset "mglmLevenberg" begin
        off = logls(counts)
        check_fit("ml_null", mglmLevenberg(counts, design; dispersion=tagwise, offset=off))
        check_fit("ml_y", mglmLevenberg(counts, design; dispersion=tagwise, offset=off, start_method="y"))
        check_fit("ml_y_wvec", mglmLevenberg(counts, design; dispersion=0.1, offset=off, weights=r("wvec"), start_method="y"))
        check_fit("ml_y_wmat", mglmLevenberg(counts, design; dispersion=0.1, offset=off, weights=r("weights"), start_method="y"))
        check_fit("ml_empty", mglmLevenberg(counts, design[:, 1:0]; dispersion=0.1, offset=off))
        @test_throws ArgumentError mglmLevenberg(counts, design; start_method="bogus")
    end

    @testset "mglmOneWay and designAsFactor" begin
        off = logls(sparse)
        check_fit("mow_group", mglmOneWay(sparse; group=r("group3"), dispersion=0.2, offset=off))
        check_fit("mow_design", mglmOneWay(sparse; design=design3, dispersion=0.2, offset=off))
        @test designAsFactor(design3) == r("design_as_factor")
        cov = [1.2, 0.3, -0.5, 0.8, -1.1, 0.4]
        @test designAsFactor(hcat(ones(6), round.(cov))) == r("design_as_factor_cov")
    end

    @testset "predFC" begin
        @test close_to_ref(predFC(counts; design, prior_count=2, dispersion=0.1), r("predfc"); rtol=RTOL_ITER, atol=1e-10)
    end

    @testset "input checks" begin
        @test_throws ArgumentError glmFit(counts; design=hcat(ones(6), ones(6)), dispersion=0.1)
        @test_throws ArgumentError glmFit(counts; design)
        @test_throws DimensionMismatch glmFit(counts; design, dispersion=[0.1, 0.2])
        @test_throws DimensionMismatch glmFit(counts; design=ones(5, 1), dispersion=0.1)
        @test_throws ArgumentError glmFit(counts; design, dispersion=[NaN; tagwise[2:end]])
    end
end
