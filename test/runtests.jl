# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR
using CategoricalArrays: categorical, levels
using DataFrames: DataFrame, names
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
end
