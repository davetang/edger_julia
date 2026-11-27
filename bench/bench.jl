# Time the main pipelines on bench/data/counts.bin (bench/make_data.R), the
# same steps as bench/bench.R. Each step is run once (the first run includes
# compilation) and then `reps` times; the fastest of those is reported.
#
#   julia --project=. -t 1 bench/bench.jl
#   julia --project=. -t 6 bench/bench.jl
#
# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR

const NGENES = 20_000
const NLIB = 50
const REPS = 3

counts = Matrix{Int}(reshape(reinterpret(Int32, read(joinpath(@__DIR__, "data", "counts.bin"))), NGENES, NLIB))
group = repeat(["A", "B"]; inner=25)
batch = repeat(1:5, 10)
design = hcat(ones(NLIB), [Float64(b == k) for b in batch, k in 2:5], Float64.(group .== "B"))

function timeit(name, f)
    first = @elapsed value = f()
    best = Inf
    for _ in 1:REPS
        GC.gc()
        best = min(best, @elapsed f())
    end
    println(rpad(name, 28), lpad(string(round(best; digits=3)), 9), lpad(string(round(first; digits=3)), 10))
    return value
end

println("EdgeR.jl, Julia $(VERSION), $(Threads.nthreads()) thread(s)")
println(rpad("step", 28), lpad("best", 9), lpad("first", 10))
y = timeit("DGEList + normLibSizes", () -> normLibSizes(DGEList(counts; group)))
y = timeit("filterByExpr", () -> getindex(y, filterByExpr(y; design), :; keep_lib_sizes=false))
println("genes kept: ", size(y, 1))
y = timeit("estimateDisp", () -> estimateDisp(y; design))
fit = timeit("glmQLFit", () -> glmQLFit(y; design))
qlf = timeit("glmQLFTest", () -> glmQLFTest(fit; coef=size(design, 2)))
fitl = timeit("glmQLFit(legacy)", () -> glmQLFit(y; design, legacy=true))
fit2 = timeit("glmFit", () -> glmFit(y; design))
lrt = timeit("glmLRT", () -> glmLRT(fit2; coef=size(design, 2)))
tt = timeit("topTags", () -> topTags(qlf; n=Inf))
yc = timeit("estimateDisp (classic)", () -> estimateDisp(y))
et = timeit("exactTest", () -> exactTest(yc))
println("DE (QL, FDR 0.05): ", count(<(0.05), EdgeR.p_adjust(qlf.table.PValue; method="BH")))
