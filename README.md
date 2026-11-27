# EdgeR.jl

A Julia port of [edgeR](https://bioconductor.org/packages/edgeR/), the
Bioconductor package for differential expression analysis of count data
(RNA-seq, ChIP-seq, CRISPR screens and more). It tracks **edgeR 5.0.0
(Bioconductor 3.24)**, and every ported function is tested against output from
that edgeR release.

This is an unofficial port. It is not affiliated with or endorsed by the edgeR
authors.

**Status:** early development; Phases 0–6 and the performance work are done.
Ported: `DGEList`, `cpm`, `aveLogCPM`, `normLibSizes`, `filterByExpr`,
negative binomial GLMs with likelihood ratio tests (`glmFit`, `glmLRT`,
`topTags`, `decideTests`), dispersion estimation (`estimateDisp`, with or
without a design, including `robust = true`, and the older
`estimateGLMCommonDisp`/`TrendedDisp`/`TagwiseDisp`/`RobustDisp`), the
quasi-likelihood pipeline (`glmQLFit`, `glmQLFTest` with UPSHOT/TREAT
thresholds, `glmTreat`), the classic pipeline (`estimateCommonDisp`,
`estimateTagwiseDisp`, `exactTest`, `binomTest`), differential splicing
(`diffSpliceDGE`, `diffSplice`), gene set tests (`camera`, `fry`),
utilities (`goodTuring`, `sumTechReps`, `thinCounts`), file readers
(`readDGE`, and `featureCounts2DGEList` for featureCounts' text output) and
the values behind the plots (`plotMDS`, `plotMD`, `plotBCV`, `plotQLDisp`,
`plotSmear`, `plotSpliceDGE`, `plotSplice`: they return what R would draw,
for any plotting package), all matching edgeR closely on the reference
tests. See
[PLAN.md](PLAN.md) for the roadmap and for the places where this port
deliberately differs from edgeR 5.0.0 (including two bugs it does not
copy).

```julia
using EdgeR
y = DGEList(counts; group=["A", "A", "A", "B", "B", "B"])
y = getindex(y, filterByExpr(y), :; keep_lib_sizes=false)   # y[keep, , keep.lib.sizes=FALSE]
y = normLibSizes(y)                 # TMM by default
logcpm = cpm(y; log=true)

fit = glmQLFit(y; robust=true)      # design ~group: "(Intercept)", "groupB"
qlf = glmQLFTest(fit; coef="groupB")
topTags(qlf)
tr = glmTreat(fit; coef="groupB", lfc=log2(1.5))   # fold changes above 1.5
topTags(tr)
```

Counts can come from files: `readDGE(files; header=false)` collates
htseq-count style files, one per library, and
`featureCounts2DGEList("counts.txt")` reads featureCounts' output (and its
`counts.txt.summary`).

For other designs pass `design`, a matrix or a `DataFrame` whose column names
name the coefficients, and test contrasts with `contrast=[-1, 1, 0]`. The
likelihood ratio pipeline is `estimateDisp(y; design)`, `glmFit` and
`glmLRT`; the classic one, for two groups, is

```julia
y = estimateDisp(y)                 # no design: classic mode
et = exactTest(y)                   # group B relative to group A
topTags(et)
```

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

## Development

```sh
./setup.sh            # Julia 1.13 in ~/julia, plus the R reference env (Linux)
julia --project=. -e 'using Pkg; Pkg.test()'
```

`./setup.sh julia` is enough to run the tests. The R environment (`edger-ref`,
via micromamba) is only needed to regenerate the reference outputs:

```sh
micromamba run -n edger-ref Rscript test/reference/make_refs.R
```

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
