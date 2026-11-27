# SPDX-License-Identifier: GPL-2.0-or-later
#
# removeExt, readDGE and featureCounts2DGEList against
# test/reference/cases/readers.R, which also writes the input files.

let case = "readers"
    r(name) = ref(case, name)
    dir = joinpath(@__DIR__, "reference", "data", case, "files")

    @testset "removeExt" begin
        k = 1
        while has_ref(case, "rx_in_$k")
            @test removeExt(r("rx_in_$k")) == r("rx_out_$k")
            k += 1
        end
        @test k == 9
        @test removeExt(["a_1", "b_1"]; sep="_") == r("rx_sep")
    end

    function check_dge(name, y)
        @test y.counts == r("$(name)_counts")
        @test y.rownames == r("$(name)_rownames")
        @test y.colnames == r("$(name)_colnames")
        @test y.samples.lib_size == r("$(name)_lib_size")
        @test String.(y.samples.group) == r("$(name)_group")
        if has_ref(case, "$(name)_genes")
            @test check_table(y.genes, r("$(name)_genes"))
        else
            @test y.genes === nothing
        end
        if has_ref(case, "$(name)_prop")
            @test close_to_ref(y.samples.PropAssigned, r("$(name)_prop"); rtol=1e-15)
        end
    end

    @testset "readDGE" begin
        files = ["s1.counts", "s2.counts", "s3.counts"]
        y = @test_logs (:info, "Meta tags detected: __no_feature, __ambiguous") readDGE(files; path=dir, header=false,
                                                                                         group=["A", "B", "B"])
        check_dge("htseq", y)
        @test y.samples.files == files
        targets = DataFrame(files=["lib1.tsv", "lib2.tsv"], group=["ctl", "trt"], batch=[1, 2])
        yt = readDGE(targets; path=dir, columns=(1, 3), labels=["L1", "L2"])
        check_dge("targets", yt)
        @test yt.samples.batch == [1, 2]
        check_dge("named", readDGE(["lib1.tsv", "lib2.tsv"]; path=dir, columns=("id", "count")))
        # targets without labels: names from the files
        @test readDGE(select(targets, Not(:group)); path=dir, columns=(1, 3)).colnames == ["lib1", "lib2"]

        mktempdir() do tmp
            write(joinpath(tmp, "dup.txt"), "a\t1\nb\t2\na\t3\n")
            @test_throws ArgumentError("There are 1 repeated row names in $(joinpath(tmp, "dup.txt")). Row names must be unique.") readDGE(
                ["dup.txt"]; path=tmp, header=false)
            write(joinpath(tmp, "q.txt"), "\"id\"\t\"n\"\n\"x\"\t2.5\n\n\"y\"\tNA\n")
            @test_throws ArgumentError readDGE(["q.txt"]; path=tmp)       # NA counts
            write(joinpath(tmp, "q.txt"), "\"id\"\t\"n\"\n\"x\"\t2.5\n\n\"y\"\t4\n")
            yq = readDGE(["q.txt"]; path=tmp)
            @test yq.rownames == ["x", "y"] && yq.counts == reshape([2.5, 4.0], 2, 1) && yq.colnames == ["q"]
            @test_throws ArgumentError readDGE(DataFrame(name=["q.txt"]); path=tmp)
            @test_throws ArgumentError readDGE(["q.txt"]; path=tmp, columns=("id", "count"))
        end
    end

    @testset "featureCounts2DGEList" begin
        for name in ("fc_gene", "fc_simple", "fc_exon")
            check_dge(name, featureCounts2DGEList(joinpath(dir, name * ".txt")))
        end
        @test eltype(featureCounts2DGEList(joinpath(dir, "fc_gene.txt")).counts) == Int
        y = featureCounts2DGEList(joinpath(dir, "fc_simple.txt"); summary=nothing)
        @test !hasproperty(y.samples, :PropAssigned)
        @test y.counts == r("fc_simple_counts")

        mktempdir() do tmp
            # without a summary file the counts are all columns after Length
            cp(joinpath(dir, "fc_exon.txt"), joinpath(tmp, "fc.txt"))
            @test_throws ArgumentError featureCounts2DGEList(joinpath(tmp, "fc.txt"))   # gene_name is not a count
            lines = readlines(joinpath(dir, "fc_gene.txt"))
            write(joinpath(tmp, "meta.txt"), join([lines; lines[3]], "\n"))
            @test_throws ArgumentError("Meta-feature counts should have unique row.names") featureCounts2DGEList(
                joinpath(tmp, "meta.txt"))
            write(joinpath(tmp, "other.txt"), "id\tcount\na\t1\n")
            @test_throws ArgumentError featureCounts2DGEList(joinpath(tmp, "other.txt"))
            # fractional counts (--fraction) stay as Float64
            write(joinpath(tmp, "frac.txt"), "# featureCounts\nGeneid\tChr\tStart\tEnd\tStrand\tLength\ts.bam\n" *
                                             "g1\tchr1\t1\t10\t+\t10\t2.5\ng2\tchr1\t20\t30\t+\t11\t3\n")
            yf = featureCounts2DGEList(joinpath(tmp, "frac.txt"))
            @test yf.counts == reshape([2.5, 3.0], 2, 1) && yf.colnames == ["s"] && yf.rownames == ["g1", "g2"]
        end
    end
end
