# The figure of the vignette (vignettes/figures/plots.png): the analysis of
# vignettes/edgeR-users.md, drawn with the Makie extension. Needs CairoMakie:
#
#   julia --project=<an environment with EdgeR, CairoMakie, DataFrames> vignettes/figures.jl
#
# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR, CairoMakie, DataFrames, DelimitedFiles

datadir = joinpath(@__DIR__, "data")
x, header = readdlm(joinpath(datadir, "counts.tsv"), '\t'; header=true)
s, sheader = readdlm(joinpath(datadir, "samples.tsv"), '\t', String; header=true)
samples = DataFrame(s, vec(sheader))
y = DGEList(Int.(x[:, 2:end]); group=samples.group, rownames=string.(x[:, 1]), colnames=samples.sample)
y = normLibSizes(getindex(y, filterByExpr(y), :; keep_lib_sizes=false))
design = model_matrix("~ patient + group", samples)
y = estimateDisp(y; design)
fit = glmQLFit(y; design)
qlf = glmQLFTest(fit; coef="groupTreated")

fig = Figure(size=(1000, 760))
plotMDS!(fig[1, 1], y)
plotMD!(fig[1, 2], qlf)
plotBCV!(fig[2, 1], y)
plotQLDisp!(fig[2, 2], fit)
save(joinpath(@__DIR__, "figures", "plots.png"), fig; px_per_unit=1)
