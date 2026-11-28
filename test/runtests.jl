# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR
using CategoricalArrays: categorical, levels
using DataFrames: DataFrame, Not, names, nrow, select
using LinearAlgebra: diagm
using Random
using Logging
using Test

include("reftools.jl")
using .RefTools

@testset "EdgeR.jl" begin
    @testset "reference harness" begin
        include("test_harness.jl")
    end
    @testset "DGEList" begin
        include("test_dgelist.jl")
    end
    @testset "cpm and friends" begin
        include("test_cpm.jl")
    end
    @testset "normLibSizes" begin
        include("test_normlibsizes.jl")
    end
    @testset "filterByExpr" begin
        include("test_filterbyexpr.jl")
    end
    @testset "QR, deviance, p_adjust" begin
        include("test_numerics.jl")
    end
    @testset "glmFit" begin
        include("test_glm.jl")
    end
    @testset "glmLRT and topTags" begin
        include("test_lrt.jl")
    end
    @testset "dispersion" begin
        include("test_dispersion.jl")
    end
    @testset "quasi-likelihood" begin
        include("test_ql.jl")
    end
    @testset "robust estimators and R numerics" begin
        include("test_robust.jl")
    end
    @testset "classic pipeline" begin
        include("test_classic.jl")
    end
    @testset "extras: utilities and older dispersion functions" begin
        include("test_extras.jl")
    end
    @testset "differential splicing" begin
        include("test_splice.jl")
    end
    @testset "gene set tests" begin
        include("test_geneset.jl")
    end
    @testset "kegga and goana" begin
        include("test_enrichment.jl")
    end
    @testset "offset_prior" begin
        include("test_offsetprior.jl")
    end
    @testset "model_matrix" begin
        include("test_modelmatrix.jl")
    end
    @testset "file readers" begin
        include("test_readers.jl")
    end
    @testset "transcript quantifications" begin
        include("test_transcripts.jl")
    end
    @testset "plot values" begin
        include("test_plots.jl")
    end
    @testset "threads" begin
        include("test_threads.jl")
    end
    @testset "vignette" begin
        include("test_vignette.jl")
    end
end
