# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR
using Test

include("reftools.jl")
using .RefTools

@testset "EdgeR.jl" begin
    @testset "reference harness" begin
        include("test_harness.jl")
    end
end
