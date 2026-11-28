# SPDX-License-Identifier: GPL-2.0-or-later
#
# The Makie extension: each drawing holds the values of the core function.
# Makie alone builds figures without a backend, which is all this needs.
#
#   julia --project=test/makie -e 'using Pkg; Pkg.instantiate()'
#   julia --project=test/makie test/makie/runtests.jl

using EdgeR, Makie, DataFrames, Logging, Test
include(joinpath(@__DIR__, "..", "reftools.jl"))
using .RefTools

plots_of(ax, T) = filter(p -> p isa T, ax.scene.plots)
points(p) = p[1][]
xy(x, y) = [Point2(a, b) for (a, b) in zip(x, y)]

@testset "Makie extension" begin
    @test Base.get_extension(EdgeR, :EdgeRMakieExt) !== nothing

    counts = ref("ql", "counts")
    group = ref("ql", "group")
    gn = ["g$i" for i in 1:size(counts, 1)]
    y = DGEList(counts; group, norm_factors=ref("geneset", "norm_factors"), rownames=gn)
    y.common_dispersion = only(ref("geneset", "common"))
    y.trended_dispersion = ref("geneset", "trended")
    y.tagwise_dispersion = ref("geneset", "tagwise")
    y.AveLogCPM = ref("geneset", "AveLogCPM")
    design = DataFrame([Float64.(group .== g) for g in ("A", "B", "C")], ["A", "B", "C"])

    @testset "plotMDS!" begin
        fig = Figure()
        m = plotMDS!(fig[1, 1], y)
        ax = only(filter(b -> b isa Axis, fig.content))
        t = only(plots_of(ax, Makie.Text))
        @test points(t) == xy(m.x, m.y) && t.text[] == y.colnames
        @test startswith(ax.xlabel[], "Leading logFC dim 1 (") && endswith(ax.ylabel[], "%)")
        ax2 = Axis(fig[1, 2])
        @test plotMDS!(ax2, m; points=true, dim_plot=(1, 3)).dim_plot == (1, 3)
        @test length(points(only(plots_of(ax2, Makie.Scatter)))) == size(y, 2)
    end

    fit = glmFit(y; design)
    lrt = glmLRT(fit; contrast=[-1, 1, 0])

    @testset "plotMD!" begin
        ax = Axis(Figure()[1, 1])
        v = plotMD!(ax, lrt)
        s = plots_of(ax, Makie.Scatter)
        # the background, then the groups present (B against A: up genes only)
        @test length(s) == 1 + any(==(1), v.status) + any(==(-1), v.status)
        for p in s[2:end]
            @test length(points(p)) == count(==(p.label[] == "Up" ? 1 : -1), v.status)
        end
        @test length(points(s[1])) == count(==(0), v.status)
        @test ax.title[] == string(lrt.comparison)
        ax = Axis(Figure()[1, 1])
        v = plotMD!(ax, y; column=2)
        @test points(only(plots_of(ax, Makie.Scatter))) == xy(v.x, v.y)
    end

    @testset "plotBCV! and plotQLDisp!" begin
        ax = Axis(Figure()[1, 1])
        v = plotBCV!(ax, y)
        @test points(only(plots_of(ax, Makie.Scatter))) == xy(v.A, v.tagwise)
        @test length(plots_of(ax, Makie.Lines)) == 1 && length(plots_of(ax, Makie.HLines)) == 1
        q = glmQLFit(y; design, legacy=true)
        ax = Axis(Figure()[1, 1])
        v = plotQLDisp!(ax, q)
        s = plots_of(ax, Makie.Scatter)
        @test points(s[1]) == xy(v.x, v.y) && points(s[2]) == xy(v.x, v.squeezed)
    end

    @testset "plotSmear!" begin
        ax = Axis(Figure()[1, 1])
        v = with_logger(() -> plotSmear!(ax, y; pair=["A", "B"], de_tags=gn[1:5], lowess=true), NullLogger())
        @test points(first(plots_of(ax, Makie.Scatter))) == xy(v.A, v.M)
        @test length(plots_of(ax, Makie.Lines)) == 1
    end

    @testset "plotSpliceDGE! and plotSplice!" begin
        sp = "splice"
        ysp = DGEList(ref(sp, "counts"); group=ref(sp, "group"), genes=DataFrame(ref(sp, "genes")),
                      norm_factors=ref(sp, "norm_factors"))
        ysp.tagwise_dispersion = ref(sp, "tagwise")
        ysp.trended_dispersion = ref(sp, "trended")
        ysp.common_dispersion = only(ref(sp, "common"))
        ysp.AveLogCPM = ref(sp, "AveLogCPM")
        dsp = DataFrame(EdgeR.group_design(ref(sp, "group"))...)
        ds = diffSpliceDGE(glmFit(ysp; design=dsp); coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        ax = Axis(Figure()[1, 1])
        v = plotSpliceDGE!(ax, ds)
        @test ax.title[] == v.main && ax.xticks[][2] == v.exon_id
        dn = diffSplice(glmQLFit(ysp; design=dsp); coef=2, geneid="GeneID", exonid="ExonID", verbose=false)
        ax = Axis(Figure()[1, 1])
        v = plotSplice!(ax, dn; FDR=0.5)
        @test ax.title[] == v.main
        @test length(plots_of(ax, Makie.Scatter)) == (isempty(v.marked) ? 0 : 1)
    end
end
