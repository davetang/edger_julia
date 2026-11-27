# The Julia half of compare/run.sh: run the workflows of compare/edger.R
# with EdgeR.jl on the same files and report how closely the results agree.
# Exits with status 1 if the genes kept by filterByExpr or any DE call at
# FDR 0.05 differ.
#
#   julia --project=. -t auto compare/compare.jl counts.tsv samples.tsv outdir
#
# SPDX-License-Identifier: GPL-2.0-or-later

using EdgeR
using DataFrames: DataFrame, names, nrow
using Logging: NullLogger, with_logger
using Printf: @sprintf

length(ARGS) == 3 || error("usage: julia --project=. compare/compare.jl counts.tsv samples.tsv outdir")
counts_file, samples_file, rdir = ARGS

# A tab-separated file with a header line, as read.delim reads it
function read_tsv(file)
    lines = filter(!isempty, readlines(file))
    header = String.(split(lines[1], '\t'))
    rows = [String.(split(l, '\t')) for l in lines[2:end]]
    return header, rows
end
function read_table(file)
    header, rows = read_tsv(file)
    num(s) = s == "Inf" ? Inf : s == "-Inf" ? -Inf : s == "NA" ? NaN : parse(Float64, s)
    return DataFrame([replace(h, "." => "_") => [num(r[j]) for r in rows] for (j, h) in enumerate(header)])
end
rinfo = Dict(r[1] => r[2] for r in read_tsv(joinpath(rdir, "info.tsv"))[2])

# Counts and samples
header, rows = read_tsv(counts_file)
genes = [r[1] for r in rows]
counts = [parse(Float64, r[j]) for r in rows, j in 2:length(header)]
all(isinteger, counts) && (counts = Int.(counts))
sheader, srows = read_tsv(samples_file)
length(srows) == size(counts, 2) || error("samples.tsv needs one row per column of counts")
column(name) = [r[findfirst(==(name), sheader)] for r in srows]
"group" in sheader || error("samples.tsv needs a group column")
group = column("group")
blocks = setdiff(sheader[2:end], ["group"])

# model.matrix(~ <blocks> + group): treatment contrasts, levels sorted
function dummies(x, name)
    lv = sort(unique(x))
    return [Float64(v == l) for v in x, l in lv[2:end]], ["$name$l" for l in lv[2:end]]
end
parts = [dummies(column(b), b) for b in [blocks; "group"]]
design = DataFrame(hcat(ones(length(group)), first.(parts)...), ["(Intercept)"; reduce(vcat, last.(parts))])
coef = size(design, 2)
names(design) == split(rinfo["design"], ' ') ||
    error("the design differs from R's: $(names(design)) against $(rinfo["design"]) (level order?)")

println("EdgeR.jl $(pkgversion(EdgeR)) (Julia $(VERSION), $(Threads.nthreads()) threads) against edgeR $(rinfo["edgeR"]) (R $(rinfo["R"]))")
println("Data: $(size(counts, 1)) genes x $(size(counts, 2)) libraries; design ~ ",
        join([blocks; "group"], " + "), "; testing ", names(design)[coef])
println()

# Agreement: the largest difference, relative for values above 1 and
# absolute below
agree(a, b) = maximum(abs.(a .- b) ./ max.(abs.(b), 1.0); init=0.0)
fmt(x) = x == 0 ? "0" : @sprintf("%.0e", x)
ok = true

y = DGEList(counts; group, rownames=genes)
keep = filterByExpr(y; design)
same_keep = findall(keep) == Int.(read_table(joinpath(rdir, "keep.tsv")).keep)
ok &= same_keep
println(rpad("filterByExpr", 14), same_keep ? "the same $(count(keep)) genes kept" : "DIFFERENT genes kept")
same_keep || exit(1)
y = normLibSizes(getindex(y, keep, :; keep_lib_sizes=false))
println(rpad("normLibSizes", 14), "norm factors agree to ", fmt(agree(y.samples.norm_factors, read_table(joinpath(rdir, "norm.tsv")).norm_factors)))
y = estimateDisp(y; design)
yr = estimateDisp(y; design, robust=true)
d = read_table(joinpath(rdir, "disp.tsv"))
println(rpad("estimateDisp", 14), "dispersions agree to: common ", fmt(agree([y.common_dispersion], d.common[1:1])),
        ", trended ", fmt(agree(y.trended_dispersion, d.trended)), ", tagwise ", fmt(agree(y.tagwise_dispersion, d.tagwise)),
        ", tagwise (robust) ", fmt(agree(yr.tagwise_dispersion, d.tagwise_robust)))
println()

println(rpad("workflow", 24), lpad("DE edgeR", 9), lpad("DE Julia", 9), lpad("differ", 7), lpad("top 100", 8),
        lpad("logFC", 8), lpad("stat", 8), lpad("PValue", 8))
function compare(label, name, t)
    r = read_table(joinpath(rdir, name * ".tsv"))
    fdr_r = EdgeR.p_adjust(r.PValue; method="BH")
    fdr_j = EdgeR.p_adjust(t.PValue; method="BH")
    de_r, de_j = fdr_r .< 0.05, fdr_j .< 0.05
    k = min(100, nrow(r))
    top = length(intersect(sortperm(r.PValue)[1:k], sortperm(t.PValue)[1:k]))
    stat = something(findfirst(in(names(t)), ["F", "LR"]), 0)
    s = stat == 0 ? "" : fmt(agree(t[!, ["F", "LR"][stat]], r[!, ["F", "LR"][stat]]))
    differ = count(de_r .!= de_j)
    global ok &= differ == 0
    println(rpad(label, 24), lpad(count(de_r), 9), lpad(count(de_j), 9), lpad(differ, 7), lpad(top, 8),
            lpad(fmt(agree(t.logFC, r.logFC)), 8), lpad(s, 8), lpad(fmt(agree(t.PValue, r.PValue)), 8))
end
fit = glmQLFit(y; design)
compare("glmQLFit + glmQLFTest", "ql", glmQLFTest(fit; coef).table)
compare("  robust = true", "ql_robust", glmQLFTest(glmQLFit(y; design, robust=true); coef).table)
compare("glmTreat (FC > 1.5)", "treat", glmTreat(fit; coef, lfc=log2(1.5)).table)
compare("glmFit + glmLRT", "lrt", glmLRT(glmFit(y; design); coef).table)
compare("  robust dispersions", "lrt_robust", glmLRT(glmFit(yr; design); coef).table)
yc = with_logger(() -> estimateDisp(y), NullLogger())     # "Using classic mode."
compare("exactTest (classic)", "exact", exactTest(yc).table)
println()
println("""DE: genes at FDR < 0.05. differ: genes called by one and not the other. top 100: genes shared by the
         100 smallest p-values. logFC, stat (F or LR), PValue: the largest difference (relative above 1,
         absolute below).""")
println(ok ? "Agreement: every DE call is the same." : "DISAGREEMENT: see above.")
exit(ok ? 0 : 1)
