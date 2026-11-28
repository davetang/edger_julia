# EdgeR.jl

[![CI](https://github.com/davetang/edger_julia/actions/workflows/CI.yml/badge.svg)](https://github.com/davetang/edger_julia/actions/workflows/CI.yml)

A Julia port of [edgeR](https://bioconductor.org/packages/edgeR/), the
Bioconductor package for differential expression analysis of count data
(RNA-seq, ChIP-seq, CRISPR screens and more). It tracks **edgeR 5.0.0
(Bioconductor 3.24)**, and every ported function is tested against output from
that edgeR release.

This is an unofficial port. It is not affiliated with or endorsed by the edgeR
authors.

**Status:** early development; the latest release is
[v0.1.0](https://github.com/davetang/edger_julia/releases/tag/v0.1.0). It is
installed from GitHub rather than Julia's package registry
([RELEASING.md](RELEASING.md)). Everything planned in
[PLAN.md](PLAN.md) is done, and the standard workflows give the same
results as edgeR (below).

**Coming from edgeR?** Start with the vignette,
[EdgeR.jl for edgeR users](vignettes/edgeR-users.md): an analysis from
counts to DE genes, with the edgeR code and the Julia code side by side, a
Julia primer for R users and a lookup table of functions.

## Installing

Install [Julia](https://julialang.org/install/) (1.10 or later), then in
Julia's package manager (press `]` at the `julia>` prompt):

```julia
] add https://github.com/davetang/edger_julia
```

This installs the latest commit; add `#v0.1.0` to the URL for a release.

Start Julia with `julia -t auto` to use all CPU cores.

## A quick example

RNA-seq counts from LNCaP prostate cancer cells (Li et al. 2008, *PNAS*):
four control libraries (lanes 1-4) and three treated with the androgen DHT
(lanes 5, 6 and 8).

```julia
using EdgeR, DelimitedFiles, Downloads

file = Downloads.download("https://davetang.org/file/pnas_expression.txt")
x, header = readdlm(file, '\t'; header=true)
counts = Int.(x[:, 2:8])            # lane1-lane6, lane8 (the last column is gene length)
group = ["Control", "Control", "Control", "Control", "DHT", "DHT", "DHT"]
y = DGEList(counts; group, rownames=string.(x[:, 1]), colnames=string.(vec(header)[2:8]))

y = getindex(y, filterByExpr(y), :; keep_lib_sizes=false)   # y[keep, , keep.lib.sizes=FALSE]
y = normLibSizes(y)                 # TMM by default
logcpm = cpm(y; log=true)

fit = glmQLFit(y; robust=true)      # design ~group: "(Intercept)", "groupDHT"
qlf = glmQLFTest(fit; coef="groupDHT")
topTags(qlf)
tr = glmTreat(fit; coef="groupDHT", lfc=log2(1.5))   # fold changes above 1.5
topTags(tr)
```

The same analysis in R with edgeR, to compare the results:

```r
library(edgeR)

x <- read.delim("https://davetang.org/file/pnas_expression.txt", row.names = 1)
counts <- as.matrix(x[, 1:7])       # lane1-lane6, lane8 (the last column is gene length)
group <- factor(c("Control", "Control", "Control", "Control", "DHT", "DHT", "DHT"))
y <- DGEList(counts, group = group)

keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)                # TMM by default
logcpm <- cpm(y, log = TRUE)

design <- model.matrix(~group)      # "(Intercept)", "groupDHT"
fit <- glmQLFit(y, design, robust = TRUE)
qlf <- glmQLFTest(fit, coef = "groupDHT")
topTags(qlf)
tr <- glmTreat(fit, coef = "groupDHT", lfc = log2(1.5))   # fold changes above 1.5
topTags(tr)
```

For other designs pass `design`, built from a formula with
`model_matrix("~ batch + group", samples)` (R's `model.matrix`, the formula
as a string, with R's columns and names), or any matrix or `DataFrame`
whose column names name the coefficients; test contrasts with
`contrast=[-1, 1, 0]`. The likelihood ratio pipeline is
`estimateDisp(y; design)`, `glmFit` and `glmLRT`; the classic one, for two
groups, `estimateDisp(y)` and `exactTest(y)`. Counts can come from files:
`readDGE(files; header=false)` collates htseq-count style files, one per
library, and `featureCounts2DGEList("counts.txt")` reads featureCounts'
output.

## The same results as edgeR

EdgeR.jl translates edgeR's R and C code operation by operation, and every
function is tested against output from edgeR 5.0.0. On a whole analysis
the two agree too: on 20,000 simulated genes x 50 libraries, every
standard workflow calls exactly the same genes DE, with p-values within
about 1e-8:

| Workflow | DE genes (edgeR) | DE genes (EdgeR.jl) | Calls that differ |
|---|---:|---:|---:|
| `glmQLFit` + `glmQLFTest` | 1733 | 1733 | 0 |
| the same with `robust = TRUE` | 1733 | 1733 | 0 |
| `glmTreat` (fold change above 1.5) | 1378 | 1378 | 0 |
| `glmFit` + `glmLRT` | 1714 | 1714 | 0 |
| the same with robust dispersions | 1713 | 1713 | 0 |
| `exactTest` | 1700 | 1700 | 0 |

The same holds on four public RNA-seq data sets (fly, mouse and human, 7
to 101 libraries; `compare/run_public.sh`): every DE call agrees, in every
workflow. `compare/run.sh` runs the comparison on any count table, so you
can check your own data ([compare/README.md](compare/README.md)). The places where
EdgeR.jl deliberately differs from edgeR (for example, two edgeR bugs it
does not copy) are listed in [PLAN.md](PLAN.md#deviations-from-edger).

## What is ported

- Designs: `model_matrix` (R's `model.matrix`, formulas as strings)
- Data and normalisation: `DGEList` (with `offset_prior`, new in edgeR
  5.0), `cpm`, `rpkm`, `aveLogCPM`,
  `normLibSizes` (TMM, TMMwsp, RLE, upper quartile), `filterByExpr`,
  `readDGE`, `featureCounts2DGEList` (from featureCounts' output file),
  `catchSalmon` and `catchRSEM` (transcript counts with overdispersion from
  bootstrap or Gibbs samples)
- Dispersions: `estimateDisp` (with or without a design, `robust`), and the
  older `estimateGLMCommonDisp`/`TrendedDisp`/`TagwiseDisp`/`RobustDisp`,
  `estimateCommonDisp`, `estimateTagwiseDisp`
- Tests: `glmQLFit`, `glmQLFTest` (with UPSHOT/TREAT thresholds),
  `glmTreat`, `glmFit`, `glmLRT`, `exactTest`, `binomTest`, `topTags`,
  `decideTests`
- Splicing: `diffSpliceDGE`, `topSpliceDGE`, `diffSplice`, `topSplice`
- Gene sets: `camera`, `fry`, `roast`, `mroast`, `romer`, `zscoreNBinom`, `zscoreDGE`;
  over-representation: `kegga`, `goana` (annotation given as a table), `topKEGG`, `topGO`, with
  the gene-length or abundance trend correction
- Utilities: `goodTuring`, `sumTechReps`, `thinCounts`, `q2qnbinom`,
  `equalizeLibSizes`
- Plots: `plotMDS`, `plotMD`, `plotBCV`, `plotQLDisp`, `plotSmear`,
  `plotSpliceDGE`, `plotSplice` return what R would draw; with a Makie
  backend loaded (`using CairoMakie`), `plotMDS!(fig[1, 1], y)` and the
  other `!` versions draw it.

Not ported (yet): the kallisto and oarfish readers, the binomial QL
functions, and SummarizedExperiment/Seurat conversion.

## Performance

Gene-wise computations run on Julia's threads: start Julia with `-t auto`
(or set `JULIA_NUM_THREADS`) to use them. Results are the same for any
number of threads. On 20,000 genes x 50 libraries the main pipelines take
16 s on one thread, about as long as edgeR, and 4.2 s on six cores, where
edgeR with `nthreads = 6` takes 13.8 s; see [bench/README.md](bench/README.md).
The common pipelines are compiled when the package is precompiled, so the
first call in a session is quick.

## Design in brief

- Function names follow edgeR (`normLibSizes`, `glmQLFit`, `topTags`) so the
  [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
  maps one-to-one. Argument, field and column names are edgeR's with `.`
  replaced by `_`, because Julia names cannot contain dots: `prior.count`
  becomes `prior_count` and `y$samples$lib.size` becomes `y.samples.lib_size`.
- Sample and gene tables are DataFrames; `group` is a categorical vector.
- Pure Julia: edgeR's C code is ported, not wrapped.
- Results match R to tight tolerances; see "Testing" in PLAN.md.

## Repository layout

| Path | Contents |
|---|---|
| `src/` | the package |
| `test/` | tests against edgeR's output; `test/reference/` has the R scripts that write it |
| `vignettes/` | the vignette for edgeR users, its R version, example data, and `render.jl` |
| `compare/` | run the standard workflows in R and Julia and compare the results |
| `bench/` | benchmarks against edgeR |
| `PLAN.md` | the plan, testing approach, deviations from edgeR and upstream issues |
| `NEWS.md`, `RELEASING.md` | release notes, and how to make a release |

## Development

```sh
./setup.sh            # Julia 1.13 in ~/julia, plus the R reference env (Linux)
julia --project=. -e 'using Pkg; Pkg.test()'
```

`./setup.sh julia` is enough to run the tests. The R environment (`edger-ref`,
via micromamba) is only needed to regenerate the reference outputs, the
example data and the comparisons:

```sh
micromamba run -n edger-ref Rscript test/reference/make_refs.R
```

The Makie extension has its own tests, apart because Makie is large:
`julia --project=test/makie -e 'using Pkg; Pkg.instantiate(); include("test/makie/runtests.jl")'`.

The tests run the vignette's code. After changing it, or the package's
output, regenerate the vignette's output blocks with
`julia --project=. vignettes/render.jl`.

## Credits

edgeR is developed by Yunshun Chen, Lizhong Chen, Aaron TL Lun, Davis J
McCarthy, Pedro Baldoni, Matthew E Ritchie, Belinda Phipson, Yifang Hu, Xiaobei
Zhou, Mark D Robinson and Gordon K Smyth. Parts of this port also follow
[limma](https://bioconductor.org/packages/limma/) (Gordon K Smyth and
co-authors) and R's own `stats` code, where edgeR relies on them.

If you use this package, please cite edgeR:

> Chen Y, Chen L, Lun ATL, Baldoni PL, Smyth GK (2025). edgeR v4: powerful
> differential analysis of sequencing data with expanded functionality and
> improved support for small counts and larger datasets. *Nucleic Acids
> Research* 53(2), gkaf018. <https://doi.org/10.1093/nar/gkaf018>

## Licence

EdgeR.jl is a derivative of edgeR and is released under the same terms: the GNU
General Public License, version 2 or (at your option) any later version
(SPDX: `GPL-2.0-or-later`). The full GPL-2 text is in [LICENSE](LICENSE).
