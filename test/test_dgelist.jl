# SPDX-License-Identifier: GPL-2.0-or-later
#
# DGEList against test/reference/cases/dgelist.R

let case = "dgelist"
    counts = ref(case, "counts")
    group = ref(case, "group")
    y = DGEList(counts; group)

    @testset "construction" begin
        s = ref(case, "samples")
        @test y.colnames == s.rownames
        @test y.rownames == string.(1:size(counts, 1))
        @test string.(y.samples.group) == s.group
        @test string.(levels(y.samples.group)) == ref(case, "group_levels")
        @test close_to_ref(y.samples.lib_size, s.lib_size; rtol=0)
        @test close_to_ref(y.samples.norm_factors, s.norm_factors; rtol=0)
        @test y.counts == counts && y.counts !== counts

        s1 = ref(case, "nogroup_samples")
        @test string.(DGEList(counts).samples.group) == s1.group
    end

    @testset "user library sizes, factors and levels" begin
        lib = ref(case, "custom_lib_size")
        nf = ref(case, "custom_norm_factors")
        yc = DGEList(counts; group=categorical(group; levels=["B", "A"]), lib_size=lib, norm_factors=nf)
        s = ref(case, "custom_samples")
        @test string.(yc.samples.group) == s.group
        @test string.(levels(yc.samples.group)) == ref(case, "custom_group_levels")
        @test close_to_ref(yc.samples.lib_size, s.lib_size; rtol=0)
        @test close_to_ref(getOffset(yc), ref(case, "custom_offset"))
        @test close_to_ref(getNormLibSizes(yc), ref(case, "custom_norm_lib_sizes"))
        @test close_to_ref(getNormLibSizes(yc; log=true), ref(case, "custom_norm_lib_sizes_log"))
        @test close_to_ref(getNormLibSizes(counts), ref(case, "matrix_norm_lib_sizes"); rtol=0)
    end

    @testset "remove_zeros" begin
        y0 = @test_logs (:info, r"Removing 2 rows") DGEList(counts; group, remove_zeros=true)
        @test y0.rownames == ref(case, "remove_zeros_rownames")
        @test close_to_ref(y0.samples.lib_size, ref(case, "remove_zeros_lib_size"); rtol=0)
    end

    @testset "subsetting" begin
        keep = ref(case, "keep")
        @test close_to_ref(y[keep, :].samples.lib_size, ref(case, "subset_kept_lib_size"); rtol=0)
        @test close_to_ref(getindex(y, keep, :; keep_lib_sizes=false).samples.lib_size,
                           ref(case, "subset_new_lib_size"); rtol=0)
        @test string.(levels(y[:, 1:3].samples.group)) == ref(case, "subset_cols_levels")
        @test y[["5", "10"], ["Sample2", "Sample4"]].counts == ref(case, "subset_by_name")
        @test size(y[3, :]) == (1, 6)
        @test_throws BoundsError y[trues(3), :]
        @test_throws KeyError y[["no_such_gene"], :]
    end

    @testset "input checks" begin
        @test_throws ArgumentError DGEList([1 -1; 2 3])
        @test_throws ArgumentError DGEList([1.0 NaN; 2 3])
        @test_throws ArgumentError DGEList([1.0 Inf; 2 3])
        @test_throws ArgumentError DGEList(zeros(0, 3))
        @test_throws DimensionMismatch DGEList(counts; group=["A", "B"])
        @test_throws DimensionMismatch DGEList(counts; lib_size=[1.0, 2.0])
        @test_throws ArgumentError DGEList(counts; norm_factors=[1, 1, 1, 1, 1, 0])
        @test_logs (:warn, r"don't multiply to 1") DGEList(counts; norm_factors=fill(2.0, 6))
        @test_logs (:warn, r"library size is zero") DGEList([0 1; 0 2])
    end

    @testset "samples and genes tables" begin
        yg = DGEList(counts; samples=DataFrame(group=group, batch=1:6),
                     genes=DataFrame(id=y.rownames))
        @test string.(yg.samples.group) == string.(group)
        @test names(yg.samples) == ["group", "lib_size", "norm_factors", "batch"]
        @test yg[2:3, :].genes.id == ["2", "3"]
        # A copy's sample table is independent
        yc = copy(yg)
        yc.samples.norm_factors .= 2
        @test all(==(1), yg.samples.norm_factors)
    end
end
