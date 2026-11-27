# SPDX-License-Identifier: GPL-2.0-or-later
#
# Phase 0: the references written by test/reference/cases/smoke.R read back
# exactly, and the comparison helper behaves.

@testset "manifest matches the tracked edgeR" begin
    m = ref_manifest()
    @test VersionNumber(m["edgeR"]) == EdgeR.EDGER_VERSION
    @test m["bioconductor"] == "3.24"
end

@testset "values round-trip exactly" begin
    d = ref("smoke", "format_doubles")
    @test eltype(d) == Union{Missing,Float64}
    expected = [1/3, 0.1, -2.5e-300, 5e-324, 2.2250738585072014e-308,
                1.7976931348623157e308, -0.0, Inf, -Inf]
    @test all(isequal.(d[1:9], expected))   # isequal: bitwise, so -0.0 != 0.0
    @test isnan(d[10])                      # NaN stays NaN ...
    @test ismissing(d[11])                  # ... and NA becomes missing
    @test d[12] === 1.2345678901234568e17

    @test isequal(ref("smoke", "format_integers"), [0, -7, typemax(Int32), missing])
    @test isequal(ref("smoke", "format_logicals"), [true, false, missing])
    @test isequal(ref("smoke", "format_strings"),
                  ["gene_1", "", "NA_not_missing", "3.14", missing, "TRUE"])
    e = ref("smoke", "format_empty")
    @test e isa Vector{Float64} && isempty(e)

    m = ref("smoke", "format_matrix")
    @test size(m) == (2, 3)
    @test isequal(m, [1.5 NaN 0.0; missing -Inf 1e-10])

    t = ref("smoke", "format_table")
    @test keys(t) == (:rownames, :logFC, :PValue, :group, :keep, :count)
    @test t.rownames == ["g1", "g2", "g3"]
    @test isequal(t.logFC, [1.25, -0.5, missing])
    @test t.PValue == [1e-12, 0.5, 1.0]
    @test t.group == ["A", "B", "A"]
    @test isequal(t.keep, [true, false, missing])
    @test isequal(t.count, [10, 0, missing])
end

@testset "simulated data set" begin
    counts = ref("smoke", "sim_counts")
    @test counts isa Matrix{Int}
    @test size(counts) == (200, 6)
    @test all(iszero, counts[50:51, :])
    @test ref("smoke", "sim_group") == ["A", "A", "A", "B", "B", "B"]
    # Library sizes are integer sums, so they must match R exactly.
    @test close_to_ref(vec(sum(counts; dims=1)), ref("smoke", "sim_lib_size"); rtol=0)
end

# A mismatch must return false and log exactly one diagnostic.
rejects(actual, expected; kw...) =
    !(@test_logs (:info, r"^close_to_ref: ") close_to_ref(actual, expected; kw...))

@testset "close_to_ref" begin
    @test close_to_ref([1.0, NaN, missing, Inf], [1.0 + 1e-13, NaN, missing, Inf])
    @test close_to_ref(2.0, [2.0])
    @test close_to_ref([2.0], 2.0)
    @test close_to_ref([1 2; 3 4], [1.0 2.0; 3.0 4.0])
    @test close_to_ref([1.0, 2.0], [1.0, 2.0 + 1e-9]; rtol=RTOL_ITER)
    @test close_to_ref([0.0], [1e-14]; atol=1e-13)
    @test rejects([1.0, 2.0], [1.0, 2.0 + 1e-9])
    @test rejects([1.0], [1.0, 2.0])
    @test rejects([1.0 2.0], [1.0, 2.0])
    @test rejects([missing], [1.0])
    @test rejects([NaN], [missing])
    @test rejects([NaN], [1.0])
    @test rejects([Inf], [-Inf])
    @test rejects([Inf], [1e308])
    @test rejects(["A"], ["B"])
end
