# EdgeR.jl for edgeR users

*A differential expression analysis in Julia, step by step, next to the edgeR code you already know.*

EdgeR.jl is a port of [edgeR](https://bioconductor.org/packages/edgeR/)
5.0.0 (Bioconductor 3.24) to Julia. The statistics are the same, line for
line: edgeR's R and C code were translated rather than reimplemented, and
every function is tested against output from edgeR itself. On real-sized
data the two give the same DE genes, with p-values that agree to about
eight significant digits (section 13 shows how to check this on your own
data).

This vignette walks through the analysis of the edgeR User's Guide in
Julia: reading counts, filtering, normalisation, the design matrix,
dispersions, quasi-likelihood tests, fold-change thresholds, contrasts,
and the older likelihood ratio and exact tests. Each step shows the edgeR
code first and then the Julia code, with its output. It assumes you know
edgeR; it assumes no Julia.

EdgeR.jl is in early development and not yet registered as a Julia
package. It is not affiliated with or endorsed by the edgeR authors.

## Contents

1. [Setting up](#1-setting-up)
2. [Julia for R users in one table](#2-julia-for-r-users-in-one-table)
3. [The example data](#3-the-example-data)
4. [A DGEList](#4-a-dgelist)
5. [Filtering and normalisation](#5-filtering-and-normalisation)
6. [The design matrix](#6-the-design-matrix)
7. [Exploring the samples](#7-exploring-the-samples)
8. [Dispersions](#8-dispersions)
9. [Quasi-likelihood tests](#9-quasi-likelihood-tests)
10. [Fold-change thresholds and contrasts](#10-fold-change-thresholds-and-contrasts)
11. [Likelihood ratio tests and exact tests](#11-likelihood-ratio-tests-and-exact-tests)
12. [Saving results](#12-saving-results)
13. [Checking the results against edgeR](#13-checking-the-results-against-edger)
14. [From edgeR to EdgeR.jl: a lookup table](#14-from-edger-to-edgerjl-a-lookup-table)
15. [What is different, and what is missing](#15-what-is-different-and-what-is-missing)
16. [Speed](#16-speed)

## 1. Setting up

Install Julia with [juliaup](https://julialang.org/install/), Julia's
version manager (the equivalent of installing R itself), then start Julia
from a terminal. `-t auto` lets EdgeR.jl use all your CPU cores (section
16):

```sh
julia -t auto
```

This opens the Julia REPL, Julia's console. Typing `]` at the `julia>`
prompt switches it to the package manager (the prompt becomes `pkg>`),
Julia's `install.packages()`; backspace switches back. EdgeR.jl is
installed from GitHub; DataFrames (data frames, as in R) and
DelimitedFiles (reading tab-separated files) come from Julia's package
registry:

```
pkg> add https://github.com/davetang/edger_julia
pkg> add DataFrames DelimitedFiles
```

(In a script: `using Pkg; Pkg.add(url="https://github.com/davetang/edger_julia")`. Add
`#v0.1.0` to the URL to install a release rather than the latest commit.)
Every package is installed once; in each session load what you use, as
with `library()`:

```julia
using EdgeR, DataFrames, DelimitedFiles
```

The first `using EdgeR` after installing precompiles the package, which
takes a minute or so, once; after that it loads in a few seconds. Help
works as in R: `?topTags` at the REPL shows the documentation of
`topTags`.

## 2. Julia for R users in one table

Most of an edgeR script carries over almost word for word. The
differences that matter here:

| R | Julia | Notes |
|---|---|---|
| `library(edgeR)` | `using EdgeR` | |
| `x <- c(1, 2, 3)` | `x = [1, 2, 3]` | |
| `y$samples$lib.size` | `y.samples.lib_size` | fields use `.`; names have `_` where edgeR has `.` |
| `f(y, prior.count = 2)` | `f(y; prior_count=2)` | keyword arguments: `_` for `.`; `;` before them is optional |
| `f(y, design = design)` | `f(y; design)` | after `;`, a name alone means `name=name` |
| `y[keep, ]` | `y[keep, :]` | a missing index is written `:` |
| `log2(x + 1)` | `log2.(x .+ 1)` | a dot makes a function or operator elementwise |
| `sum(p < 0.05)` | `count(<(0.05), p)` | or `sum(p .< 0.05)` |
| `NULL`, `NA`, `TRUE` | `nothing`, `NaN` or `missing`, `true` | |
| `factor(x)` | a categorical vector | `DGEList` makes `group` one for you |
| `model.matrix(~a + b, data = d)` | `model_matrix("~a + b", d)` | the formula is a string |
| `head(df)`, `nrow(df)` | `first(df, 6)`, `nrow(df)` | DataFrames.jl |
| `?topTags` | `?topTags` | at the REPL |

Indexing starts at 1, as in R. Strings use double quotes. As in R's
console, the REPL prints the value of each line you enter; ending the line
with `;` suppresses that.

## 3. The example data

The data are simulated counts for 5,000 genes in six libraries: a control
and a treated sample from each of three patients, the paired design of
many small experiments. Genes 1-250 go up 2- to 4-fold with treatment and
genes 251-500 down by as much. They ship with EdgeR.jl
(`vignettes/data/`, written by `make_example.R` there), as a count table
and a sample sheet:

```r
counts <- read.delim("counts.tsv", row.names = 1)
samples <- read.delim("samples.tsv")
```

```julia
datadir = joinpath(pkgdir(EdgeR), "vignettes", "data")
x, header = readdlm(joinpath(datadir, "counts.tsv"), '\t'; header=true)
genes = string.(x[:, 1])          # the first column: gene IDs
counts = Int.(x[:, 2:end])        # the rest: a genes x libraries matrix
size(counts)
```

<!-- output -->
```
(5000, 6)
```

```julia
s, sheader = readdlm(joinpath(datadir, "samples.tsv"), '\t', String; header=true)
samples = DataFrame(s, vec(sheader))
```

<!-- output -->
```
6×3 DataFrame
 Row │ sample  patient  group
     │ String  String   String
─────┼──────────────────────────
   1 │ P1_ctl  P1       Control
   2 │ P1_trt  P1       Treated
   3 │ P2_ctl  P2       Control
   4 │ P2_trt  P2       Treated
   5 │ P3_ctl  P3       Control
   6 │ P3_trt  P3       Treated
```

`readdlm` returns a plain matrix and the header line. The
[CSV.jl](https://github.com/JuliaData/CSV.jl) package reads files straight
into a data frame, like `read.delim`, if you prefer:
`CSV.read("samples.tsv", DataFrame)`.

## 4. A DGEList

```r
y <- DGEList(counts, group = samples$group)
```

```julia
y = DGEList(counts; group=samples.group, rownames=genes, colnames=samples.sample)
```

<!-- output -->
```
DGEList with 5000 genes and 6 samples
 sample  group    lib_size   norm_factors
──────────────────────────────────────────
 P1_ctl  Control  1.28015e7           1.0
 P1_trt  Treated  9.19615e6           1.0
 P2_ctl  Control  1.17124e7           1.0
 P2_trt  Treated  9.6987e6            1.0
 P3_ctl  Control  1.06065e7           1.0
 P3_trt  Treated  1.27217e7           1.0
```

A Julia matrix has no row or column names, so they are given to `DGEList`
separately. The fields are those of edgeR's `DGEList`, with `_` for `.`:
`y.counts`, `y.samples` (a data frame with `group`, `lib_size` and
`norm_factors`), `y.genes`, and later `y.common_dispersion` and so on.

## 5. Filtering and normalisation

```r
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
```

```julia
keep = filterByExpr(y)
y = getindex(y, keep, :; keep_lib_sizes=false)
y = normLibSizes(y)
```

<!-- output -->
```
DGEList with 4550 genes and 6 samples
 sample  group    lib_size   norm_factors
──────────────────────────────────────────
 P1_ctl  Control  1.27997e7      1.03642
 P1_trt  Treated  9.19503e6      0.979504
 P2_ctl  Control  1.17108e7      1.02491
 P2_trt  Treated  9.69757e6      0.952471
 P3_ctl  Control  1.06051e7      1.03451
 P3_trt  Treated  1.27202e7      0.9754
```

`filterByExpr` uses `y.samples.group` (or a `design`) as in edgeR, and
returns a vector of `true`/`false`. `y[keep, :]` subsets as `y[keep, ]`
does, keeping the library sizes; edgeR's `keep.lib.sizes = FALSE` needs
the function form of indexing, `getindex`, which takes keyword arguments.
`normLibSizes` is TMM by default, as in edgeR (`calcNormFactors` is its
old name; use `normLibSizes`).

```julia
count(keep)
```

<!-- output -->
```
4550
```

## 6. The design matrix

`model_matrix` is R's `model.matrix`, with the formula written as a
string:

```r
design <- model.matrix(~patient + group, data = samples)
```

```julia
design = model_matrix("~ patient + group", samples)
```

<!-- output -->
```
6×4 DataFrame
 Row │ (Intercept)  patientP2  patientP3  groupTreated
     │ Float64      Float64    Float64    Float64
─────┼─────────────────────────────────────────────────
   1 │         1.0        0.0        0.0           0.0
   2 │         1.0        0.0        0.0           1.0
   3 │         1.0        1.0        0.0           0.0
   4 │         1.0        1.0        0.0           1.0
   5 │         1.0        0.0        1.0           0.0
   6 │         1.0        0.0        1.0           1.0
```

The columns, their names and their order are R's: string columns are
factors with treatment contrasts (one column per level after the first),
numeric columns are covariates, and `0 +` (no intercept), interactions
(`*`, `:`), nested terms (`~ group + group:batch`) and `factor(x)` work as
in R. `groupTreated` is the treatment effect, within patients. Levels are
sorted alphabetically, as R's `factor()` sorts them (by character code:
with ASCII names that is the same); to choose the order, make the column
a categorical vector, `samples.group = categorical(samples.group;
levels=["Treated", "Control"])` (from the CategoricalArrays package). The
design is a data frame whose column names name the coefficients in the
results; any numeric matrix works too. Without a `design`, the fitting
functions use `~group`, as edgeR does.

## 7. Exploring the samples

edgeR's plotting functions draw with R graphics. In EdgeR.jl the
functions of the same names compute what would be drawn and return it;
the same names with `!` draw it, with [Makie](https://docs.makie.org).
`plotMDS` returns the coordinates:

```r
plotMDS(y)
```

```julia
mds = plotMDS(y)
DataFrame(sample=mds.labels, dim1=mds.x, dim2=mds.y)
```

<!-- output -->
```
6×3 DataFrame
 Row │ sample  dim1       dim2
     │ String  Float64    Float64
─────┼──────────────────────────────
   1 │ P1_ctl   0.794994   0.859926
   2 │ P1_trt  -0.740099   1.18399
   3 │ P2_ctl   0.952732  -0.245484
   4 │ P2_trt  -0.890871  -0.617935
   5 │ P3_ctl   0.76288   -0.70769
   6 │ P3_trt  -0.879636  -0.472802
```

```julia
round.(100 .* mds.var_explained[1:2])     # % variance on the two axes
```

<!-- output -->
```
2-element Vector{Float64}:
 27.0
 21.0
```

The treated libraries separate from the controls on the first axis.

To draw the plots, install a Makie backend once (`] add CairoMakie`, or
GLMakie for interactive windows) and load it: `plotMDS!`, `plotMD!`,
`plotBCV!`, `plotQLDisp!`, `plotSmear!`, `plotSpliceDGE!` and
`plotSplice!` then draw into a figure, as edgeR draws them. Each takes a
figure position (or a Makie `Axis`) and the same arguments as the function
without `!`:

```julia norun
using CairoMakie
fig = Figure(size=(1000, 760))
plotMDS!(fig[1, 1], y)
plotMD!(fig[1, 2], qlf)              # after section 9
plotBCV!(fig[2, 1], y)               # after section 8
plotQLDisp!(fig[2, 2], fit)
save("plots.png", fig)               # or display(fig)
```

![MDS, mean-difference, BCV and QL dispersion plots](figures/plots.png)

(`vignettes/figures.jl` makes this figure.) An MDS axis can come out
mirrored relative to R's: the signs of eigenvectors are arbitrary.

## 8. Dispersions

```r
y <- estimateDisp(y, design)
y$common.dispersion
```

```julia
y = estimateDisp(y; design)
y.common_dispersion
```

<!-- output -->
```
0.185031866547971
```

```julia
sqrt(y.common_dispersion)        # the common biological coefficient of variation
```

<!-- output -->
```
0.43015330586660727
```

`y.trended_dispersion` and `y.tagwise_dispersion` hold one value per
gene. `plotBCV(y)` returns the values of edgeR's BCV plot. `robust = TRUE`
is `robust=true`.

## 9. Quasi-likelihood tests

The recommended pipeline: fit a quasi-likelihood negative binomial GLM
and test the treatment coefficient.

```r
fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "groupTreated")
topTags(qlf)
```

```julia
fit = glmQLFit(y; design)
qlf = glmQLFTest(fit; coef="groupTreated")
topTags(qlf)
```

<!-- output -->
```
Coefficient:  groupTreated
 rownames  logFC     logCPM    F        PValue      FDR
 String    Float64   Float64   Float64  Float64     Float64
───────────────────────────────────────────────────────────────
 Gene0043   2.34162  11.9542   82.548   1.96104e-6  0.00892273
 Gene0125   2.75477   8.70954  64.3714  6.4986e-6   0.00929977
 Gene0460  -2.54153   8.50179  59.9497  9.09325e-6  0.00929977
 Gene0345  -2.56911   8.31577  57.9809  1.06336e-5  0.00929977
 Gene0109   2.31824   9.85577  56.8611  1.16469e-5  0.00929977
 Gene0005   2.69311   7.80219  54.6631  1.39894e-5  0.00929977
 Gene0220   2.12216  10.5214   54.3982  1.43073e-5  0.00929977
 Gene0222   2.06719   9.67718  48.6076  2.39832e-5  0.0117672
 Gene0051   1.7249   11.6678   47.7968  2.5887e-5   0.0117672
 Gene0023   2.18363   9.22552  47.21    2.7377e-5   0.0117672
```

The table is a data frame: gene IDs in the `rownames` column, then edgeR's
columns. `topTags(qlf; n=Inf)` gives every gene; `sort_by` and `p_value`
work as in edgeR.

```r
summary(decideTests(qlf))
```

```julia
dt = decideTests(qlf)
(Down=count(==(-1), dt), NotSig=count(==(0), dt), Up=count(==(1), dt))
```

<!-- output -->
```
(Down = 56, NotSig = 4417, Up = 77)
```

`decideTests` returns -1, 0 or 1 per gene (edgeR returns a one-column
matrix with these values). The QL dispersions are in `fit.s2_post`, the
prior degrees of freedom in `fit.df_prior`, and `plotQLDisp(fit)` returns
the values of edgeR's QL dispersion plot. `glmQLFit(y; design,
robust=true)` protects against outlying genes, as in edgeR.

## 10. Fold-change thresholds and contrasts

To test for fold changes above 1.5 rather than above zero:

```r
tr <- glmTreat(fit, coef = "groupTreated", lfc = log2(1.5))
topTags(tr, n = 5)
```

```julia
tr = glmTreat(fit; coef="groupTreated", lfc=log2(1.5))
topTags(tr; n=5)
```

<!-- output -->
```
Coefficient:  groupTreated
 rownames  logFC     unshrunk_logFC  logCPM    PValue      FDR
 String    Float64   Float64         Float64   Float64     Float64
─────────────────────────────────────────────────────────────────────
 Gene0043   2.34162         2.34163  11.9542   5.68489e-6  0.0238223
 Gene0125   2.75477         2.7549    8.70954  1.33754e-5  0.0238223
 Gene0460  -2.54153        -2.54166   8.50179  2.0975e-5   0.0238223
 Gene0345  -2.56911        -2.56926   8.31577  2.39253e-5  0.0238223
 Gene0005   2.69311         2.69336   7.80219  2.89103e-5  0.0238223
```

Coefficients can be given by name or number, and contrasts as vectors of
weights. Here the patient 3 against patient 2 difference, which should
find little:

```r
pat <- glmQLFTest(fit, contrast = c(0, -1, 1, 0))
sum(topTags(pat, n = Inf)$table$FDR < 0.05)
```

```julia
pat = glmQLFTest(fit; contrast=[0, -1, 1, 0])
count(<(0.05), topTags(pat; n=Inf).table.FDR)
```

<!-- output -->
```
0
```

Several coefficients at once (`coef = 2:3`, the overall patient effect)
give an F-test with one logFC column per coefficient, as in edgeR.

## 11. Likelihood ratio tests and exact tests

The older likelihood ratio pipeline:

```r
fit2 <- glmFit(y, design)
lrt <- glmLRT(fit2, coef = "groupTreated")
topTags(lrt, n = 3)
```

```julia
fit2 = glmFit(y; design)
lrt = glmLRT(fit2; coef="groupTreated")
topTags(lrt; n=3)
```

<!-- output -->
```
Coefficient:  groupTreated
 rownames  logFC     logCPM   LR       PValue       FDR
 String    Float64   Float64  Float64  Float64      Float64
───────────────────────────────────────────────────────────────
 Gene0125   2.7556   8.70954  53.3321  2.8167e-13   1.2816e-9
 Gene0460  -2.54209  8.50179  49.2381  2.26705e-12  5.15755e-9
 Gene0345  -2.56986  8.31577  48.2053  3.83846e-12  5.82166e-9
```

And the classic exact test, for two groups without other factors (here
it ignores the pairing). Without a design, `estimateDisp` uses the classic
conditional likelihood, and says so:

```r
yc <- estimateDisp(y)
et <- exactTest(yc)
topTags(et, n = 3)
```

```julia
yc = estimateDisp(y)
et = exactTest(yc)
topTags(et; n=3)
```

<!-- output -->
```
[ Info: Using classic mode.
Comparison of groups:  Treated-Control
 rownames  logFC     logCPM   PValue       FDR
 String    Float64   Float64  Float64      Float64
──────────────────────────────────────────────────────
 Gene0345  -2.56054  8.31574  7.71561e-10  2.29097e-6
 Gene0460  -2.52929  8.50177  1.00702e-9   2.29097e-6
 Gene0125   2.71463  8.70956  2.19358e-9   3.32692e-6
```

## 12. Saving results

Results are data frames. To write a table for R, Excel or anything else:

```r
write.table(topTags(qlf, n = Inf)$table, "results.tsv", sep = "\t", quote = FALSE)
```

```julia
results = topTags(qlf; n=Inf).table
file = joinpath(tempdir(), "results.tsv")
writedlm(file, [permutedims(names(results)); Matrix(results)], '\t')
foreach(println, first(readlines(file), 3))      # the first three lines of the file
```

<!-- output -->
```
rownames	logFC	logCPM	F	PValue	FDR
Gene0043	2.341615091584309	11.954232220755864	82.54795349987278	1.9610391467016836e-6	0.008922728117492661
Gene0125	2.7547665955147305	8.70953970414071	64.37142784249545	6.4985999148078325e-6	0.009299773249161737
```

(With CSV.jl: `CSV.write("results.tsv", results; delim='\t')`.) To pass
objects to and from a running R session, see
[RCall.jl](https://github.com/JuliaInterop/RCall.jl).

## 13. Checking the results against edgeR

The same analysis in R gives the same answers. `vignettes/edgeR-users.R`
is the R code of this vignette; every number above matches its output.
edgeR's `topTags(qlf, n = 5)`:

```
Coefficient:  groupTreated
             logFC    logCPM        F       PValue         FDR
Gene0043  2.341615 11.954232 82.54795 1.961039e-06 0.008922728
Gene0125  2.754767  8.709540 64.37143 6.498600e-06 0.009299773
Gene0460 -2.541532  8.501790 59.94968 9.093249e-06 0.009299773
Gene0345 -2.569114  8.315769 57.98092 1.063362e-05 0.009299773
Gene0109  2.318241  9.855774 56.86106 1.164691e-05 0.009299773
```

and EdgeR.jl's (Julia prints six significant digits by default):

```julia
topTags(qlf; n=5)
```

<!-- output -->
```
Coefficient:  groupTreated
 rownames  logFC     logCPM    F        PValue      FDR
 String    Float64   Float64   Float64  Float64     Float64
───────────────────────────────────────────────────────────────
 Gene0043   2.34162  11.9542   82.548   1.96104e-6  0.00892273
 Gene0125   2.75477   8.70954  64.3714  6.4986e-6   0.00929977
 Gene0460  -2.54153   8.50179  59.9497  9.09325e-6  0.00929977
 Gene0345  -2.56911   8.31577  57.9809  1.06336e-5  0.00929977
 Gene0109   2.31824   9.85577  56.8611  1.16469e-5  0.00929977
```

To compare on your own data, `compare/run.sh` in the EdgeR.jl repository
runs the standard workflows (quasi-likelihood with and without
`robust`, `glmTreat`, likelihood ratio tests, the exact test) in both R
and Julia on a count table and a sample sheet in the formats of section
3, and reports how closely every result agrees. It needs R with edgeR
installed:

```sh
compare/run.sh my_counts.tsv my_samples.tsv
```

The sample sheet needs a `group` column; any other columns (batch,
patient) are blocking factors in the design. On this data set (the script
filters with the design rather than the group, so it keeps a few more
genes than section 5):

```
EdgeR.jl 0.1.0-DEV (Julia 1.13.4, 6 threads) against edgeR 5.0.0 (R 4.6.2)
Data: 5000 genes x 6 libraries; design ~ patient + group; testing groupTreated

filterByExpr  the same 4603 genes kept
normLibSizes  norm factors agree to 3e-15
estimateDisp  dispersions agree to: common 3e-14, trended 8e-14, tagwise 4e-12, tagwise (robust) 4e-12

workflow                 DE edgeR DE Julia differ top 100   logFC    stat  PValue
glmQLFit + glmQLFTest         136      136      0     100   1e-09   1e-09   2e-09
  robust = true               136      136      0     100   1e-09   1e-09   2e-09
glmTreat (FC > 1.5)            39       39      0     100   1e-09           7e-10
glmFit + glmLRT               271      271      0     100   1e-13   6e-11   2e-09
  robust dispersions          271      271      0     100   1e-13   6e-11   2e-09
exactTest (classic)           189      189      0     100   4e-12           6e-11
...
Agreement: every DE call is the same.
```

`compare/README.md` describes the report. On larger simulated data
(20,000 genes, 50 libraries) and on four public data sets (fly, mouse and
human, 7 to 101 libraries; `compare/run_public.sh`) the agreement is the
same: the same DE genes in every workflow, p-values within 3e-8.

## 14. From edgeR to EdgeR.jl: a lookup table

| edgeR | EdgeR.jl |
|---|---|
| `DGEList(counts, group = g)` | `DGEList(counts; group=g, rownames=..., colnames=...)` |
| `readDGE(files, columns = c(1, 2))` | `readDGE(files; columns=(1, 2), header=false)` |
| `featureCounts2DGEList(fc)` | `featureCounts2DGEList("counts.txt")` (reads featureCounts' output file) |
| `catchSalmon(sample.dirs = dirs)`, `catchRSEM(parent.dir = d)` | `catchSalmon(; sample_dirs=dirs)`, `catchRSEM(; parent_dir=d)` |
| `model.matrix(~batch + group, data = samples)` | `model_matrix("~batch + group", samples)` |
| `filterByExpr(y, design)` | `filterByExpr(y; design)` |
| `y[keep, , keep.lib.sizes = FALSE]` | `getindex(y, keep, :; keep_lib_sizes=false)` |
| `normLibSizes(y)`, `calcNormFactors(y)` | `normLibSizes(y)` |
| `cpm(y, log = TRUE)` | `cpm(y; log=true)` |
| `estimateDisp(y, design, robust = TRUE)` | `estimateDisp(y; design, robust=true)` |
| `glmQLFit(y, design)` | `glmQLFit(y; design)` |
| `glmQLFTest(fit, coef = 2)` | `glmQLFTest(fit; coef=2)` |
| `glmQLFTest(fit, contrast = c(-1, 1, 0))` | `glmQLFTest(fit; contrast=[-1, 1, 0])` |
| `glmTreat(fit, coef = 2, lfc = 1)` | `glmTreat(fit; coef=2, lfc=1)` |
| `glmFit(y, design)`, `glmLRT(fit, coef = 2)` | `glmFit(y; design)`, `glmLRT(fit; coef=2)` |
| `exactTest(y, pair = c("A", "B"))` | `exactTest(y; pair=("A", "B"))` |
| `topTags(res, n = 20)` | `topTags(res; n=20)` |
| `decideTests(res)` | `decideTests(res)` |
| `diffSpliceDGE(fit, geneid = "GeneID")`, `diffSplice(...)` | the same, with `;` |
| `camera(y, index, design)`, `fry(y, index, design)` | `camera(y, index; design)`, `fry(y; index, design)` |
| `roast(y, index, design)`, `mroast(...)`, `romer(...)` | `roast(y; index, design)`, `mroast(...)`, `romer(...)` (random rotations from Julia's RNG) |
| `kegga(qlf, species = "Hs")`, `topKEGG(k)` | `kegga(qlf; species="Hs")` (downloads from KEGG) or `kegga(qlf; gene_pathway, pathway_names)`, `topKEGG(k)` |
| `goana(qlf, species = "Hs")`, `topGO(g)` | `goana(qlf; gene_go, go_terms)` (the GO annotation as a table), `topGO(g)` |
| `goodTuring`, `sumTechReps`, `thinCounts`, `zscoreNBinom` | the same |
| `plotMDS(y)`, `plotMD(qlf)`, `plotBCV(y)`, `plotQLDisp(fit)`, `plotSmear(et)` | `plotMDS!(fig[1, 1], y)`, ... draw (with a Makie backend loaded); without `!` they return what would be drawn |
| `y$common.dispersion`, `fit$df.prior` | `y.common_dispersion`, `fit.df_prior` |

## 15. What is different, and what is missing

Different by design (all listed, with reasons, in
[PLAN.md](../PLAN.md#deviations-from-edger)):

- Formulas are strings, read by `model_matrix`; there are no formula
  objects. Ordered factors (R's polynomial contrasts) and `^` in formulas
  are not supported.
- `decideTests` returns a vector of -1/0/1, not a matrix. On an
  `exactTest` result it keeps up and down apart; edgeR 5.0.0 does not (a
  bug).
- `exactTest(rejection_region="smallp")` with unequal group sizes gives
  each gene its own p-value; edgeR 5.0.0 gives them all the smallest one
  (another bug, also reported in PLAN.md).
- Strings are sorted by character code, not in your locale, so group
  levels with mixed case may come in a different order than in R; give
  `group` as a categorical vector to set the order.
- Missing numbers are `NaN`.
- Plot functions without `!` return values instead of drawing; the `!`
  versions draw with Makie.

Not ported yet: the kallisto and oarfish readers,
the binomial QL functions (`binQLFit` and friends), and
SummarizedExperiment and Seurat conversion.

## 16. Speed

Julia compiles code the first time it runs. The common pipelines are
compiled when the package is installed, so the first call in a session
takes a few seconds at most, and later calls run at full speed.

Every gene-wise loop runs on Julia's threads: start Julia with `-t auto`
(or set the `JULIA_NUM_THREADS` environment variable) to use all cores.
Results are the same with any number of threads. On 20,000 genes x 50
libraries the steps above take about 16 s on one thread, much as in
edgeR, and about 4 s on six cores; edgeR with `nthreads = 6` takes 14 s
(edgeR threads the GLM fits only). See `bench/README.md` in the
repository.
