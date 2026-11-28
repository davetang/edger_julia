# SPDX-License-Identifier: GPL-2.0-or-later
#
# catchSalmon and catchRSEM against test/reference/cases/transcripts.R,
# which also writes the Salmon and RSEM output they read.

let case = "transcripts"
    r(name) = ref(case, name)
    dir = joinpath(@__DIR__, "reference", "data", case, "files")
    tol = (rtol=1e-12, atol=1e-12)

    function check_tx(name, y)
        @test close_to_ref(y.counts, r("$(name)_counts"); tol...)
        @test y.rownames == r("$(name)_rownames")
        @test y.colnames == r("$(name)_colnames")
        @test check_table(y.genes, r("$(name)_genes"); tol..., na_as_nan=true)   # NA overdispersions are NaN
        if has_ref(case, "$(name)_offset_prior")
            @test close_to_ref(y.offset_prior, r("$(name)_offset_prior"); tol...)
        end
        @test close_to_ref(y.other["overdispersion_prior"], r("$(name)_prior"); tol..., na_as_nan=true)
        @test y.other["resample_type"] == r("$(name)_type")
        @test close_to_ref(y.other["effective_length"], r("$(name)_efflen"); tol...)
    end

    @testset "catchSalmon" begin
        s1 = joinpath.(dir, "salmon1", ["s1", "s2", "s3"])
        check_tx("salmon1", catchSalmon(; sample_dirs=s1, verbose=false))
        check_tx("salmon1_keep", catchSalmon(; sample_dirs=s1, remove_version=false, impute_eff_len=false,
                                              divide=false, verbose=false))
        y2 = @test_logs (:info, r"counts not divided") catchSalmon(; parent_dir=joinpath(dir, "salmon2"), verbose=false)
        check_tx("salmon2", y2)
        l = catchSalmon(; sample_dirs=s1[1:2], DGEList=false, offset_prior=false, verbose=false)
        @test close_to_ref(l.counts, r("salmon_list_counts"); tol...)
        @test close_to_ref(l.overdispersion_prior, r("salmon_list_prior"); tol...)
        # the downstream steps take it as any DGEList
        y = catchSalmon(; sample_dirs=s1, verbose=false)
        @test size(getOffset(y)) == size(y.counts)
        @test_throws ArgumentError catchSalmon(; parent_dir=joinpath(dir, "rsem"), verbose=false)
    end

    @testset "catchRSEM" begin
        check_tx("rsem", catchRSEM(; parent_dir=joinpath(dir, "rsem"), verbose=false))
        check_tx("rsem_ngibbs", catchRSEM(; parent_dir=joinpath(dir, "rsem"), ngibbs=[50, 200], verbose=false))
        @test_throws ArgumentError catchRSEM(; parent_dir=joinpath(dir, "salmon2"), verbose=false)
    end

    @testset "splitGencodeTxNames and helpers" begin
        A = splitGencodeTxNames(["ENST1.2|ENSG9.1|-|-|A-201|A|100|lncRNA|", "ENST3|ENSG4.10|x|y|B-1|B|7|miRNA|"])
        @test names(A) == ["EnsT", "EnsG", "HavG", "HavT", "TxName", "GeneName", "AnnLength", "Type"]
        @test A.EnsT == ["ENST1", "ENST3"] && A.EnsG == ["ENSG9", "ENSG4"]
        @test splitGencodeTxNames(["a.1|b.2|c"]; remove_version=false).EnsG == ["b.2"]
        @test EdgeR._parse_json("""{"a": [1, 2.5e1, "x\\"y"], "b": null, "c": false, "d": {}}""") ==
              Dict("a" => Any[1, 25.0, "x\"y"], "b" => nothing, "c" => false, "d" => Dict{String,Any}())
        @test_throws ArgumentError EdgeR._parse_json("{\"a\": 1,}")
        # two concatenated gzip members (written by the R script)
        @test String(EdgeR._gunzip(joinpath(dir, "two_members.gz"))) == "abcdef"
        mktempdir() do tmp
            write(joinpath(tmp, "bad.gz"), UInt8[0x1f, 0x8b, 0x08, 0x00, 0x01, 0x02])
            @test_throws ErrorException EdgeR._gunzip(joinpath(tmp, "bad.gz"))
        end
    end
end
