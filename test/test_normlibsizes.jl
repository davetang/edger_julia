# SPDX-License-Identifier: GPL-2.0-or-later
#
# normLibSizes against test/reference/cases/normlibsizes.R

let case = "normlibsizes"
    r(name) = ref(case, name)

    for ds in ("sim", "sparse")
        @testset "$ds data" begin
            x = r("$(ds)_counts")
            rd(name) = r("$(ds)_$name")
            for m in ("TMM", "TMMwsp", "RLE", "upperquartile", "none")
                f = @test_logs min_level=Logging.Error normLibSizes(x; method=m)
                @test close_to_ref(f, rd(m))
            end
            @test close_to_ref(normLibSizes(x; refColumn=1), rd("TMM_ref1"))
            @test close_to_ref(normLibSizes(x; logratioTrim=0.2, sumTrim=0.1), rd("TMM_trim"))
            @test close_to_ref(normLibSizes(x; doWeighting=false), rd("TMM_unweighted"))
            @test close_to_ref(normLibSizes(x; Acutoff=-16), rd("TMM_Acutoff"))
            @test close_to_ref(normLibSizes(x; method="TMMwsp", doWeighting=false), rd("TMMwsp_unweighted"))
            @test close_to_ref(normLibSizes(x; method="TMMwsp", refColumn=2), rd("TMMwsp_ref2"))
            f = @test_logs min_level=Logging.Error normLibSizes(x; method="upperquartile", p=0.5)
            @test close_to_ref(f, rd("uq_median"))
            lib = rd("lib")
            @test close_to_ref(normLibSizes(x; lib_size=lib), rd("TMM_lib"))
            @test close_to_ref(normLibSizes(x; method="TMMwsp", lib_size=lib), rd("TMMwsp_lib"))
        end
    end

    @testset "DGEList" begin
        x = r("sim_counts")
        y = DGEList(x; group=r("dge_group"))
        yn = normLibSizes(y)
        @test close_to_ref(yn.samples.norm_factors, r("dge_norm_factors"))
        @test all(==(1), y.samples.norm_factors)       # the original is untouched
        yo = copy(y)
        yo.offset = zeros(size(y))
        @test (@test_logs (:info, r"offset matrix") normLibSizes(yo)) === yo
    end

    @testset "edge cases" begin
        # Every gene has a zero: R gives NA, the port NaN
        f = normLibSizes(r("rle_zeros_counts"); method="RLE")
        @test all(isnan, f) && all(ismissing, r("rle_zeros"))
        @test close_to_ref(normLibSizes(reshape(1:5, 5, 1)), r("single_sample"))
        @test close_to_ref(normLibSizes(zeros(4, 3)), r("all_zero"))
        @test close_to_ref(normLibSizes(r("q0_counts")), r("q0_TMM"))
    end

    @testset "names and errors" begin
        x = r("sim_counts")
        f = @test_logs (:info, r"renamed to TMMwsp") normLibSizes(x; method="TMMwzp")
        @test f == normLibSizes(x; method="TMMwsp")
        @test normLibSizes(x; method=:RLE) == normLibSizes(x; method="RLE")
        @test_throws ArgumentError normLibSizes(x; method="bogus")
        @test_throws ArgumentError normLibSizes([1 -1; 2 3])
        @test (@test_deprecated calcNormFactors(x)) == normLibSizes(x)
        y = DGEList(x)
        @test (@test_deprecated calcNormFactors(y)).samples.norm_factors == normLibSizes(y).samples.norm_factors
    end
end

@testset "User's Guide workflow" begin
    let case = "normlibsizes"
        y = DGEList(ref(case, "sim_counts"); group=ref(case, "dge_group"))
        y = getindex(y, filterByExpr(y), :; keep_lib_sizes=false)
        y = normLibSizes(y)
        s = ref(case, "workflow_samples")
        @test y.colnames == s.rownames
        @test close_to_ref(y.samples.lib_size, s.lib_size; rtol=0)
        @test close_to_ref(y.samples.norm_factors, s.norm_factors)
        @test close_to_ref(cpm(y; log=true), ref(case, "workflow_logcpm"))
    end
end
