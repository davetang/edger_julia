# EdgeR.jl news

## v0.1.1 (in development)

## v0.1.0 (28 Nov 2026)

The first release: a port of edgeR 5.0.0 (Bioconductor 3.24) covering the
standard differential expression workflows.

- Designs: `model_matrix`, R's `model.matrix` for formulas given as
  strings (factors, covariates, interactions, nested terms, no intercept),
  with R's columns and names.
- Data and normalisation: `DGEList` (with edgeR 5.0's `offset_prior`),
  `cpm`, `rpkm`, `aveLogCPM`, `normLibSizes` (TMM, TMMwsp, RLE, upper
  quartile; `renormalize_offset`), `filterByExpr`,
  `readDGE`, `featureCounts2DGEList` (from featureCounts' output file),
  `catchSalmon` and `catchRSEM` (transcript counts, overdispersion from
  bootstrap or Gibbs samples, `offset_prior` from effective lengths).
- Dispersions: `estimateDisp` (GLM and classic, `robust`), the older
  `estimateGLMCommonDisp`, `estimateGLMTrendedDisp`,
  `estimateGLMTagwiseDisp`, `estimateGLMRobustDisp`, `estimateCommonDisp`,
  `estimateTagwiseDisp`.
- Tests: `glmQLFit`, `glmQLFTest` (UPSHOT/TREAT thresholds), `glmTreat`,
  `glmFit`, `glmLRT`, `exactTest`, `binomTest`, `topTags`, `decideTests`.
- Splicing (`diffSpliceDGE`, `diffSplice`, `topSpliceDGE`, `topSplice`),
  gene set tests (`camera`, `fry`, `roast`, `mroast`, `romer`), over-representation (`kegga`, `goana`, with the trend correction for gene length or abundance), utilities (`goodTuring`, `sumTechReps`,
  `thinCounts`, `q2qnbinom`, `equalizeLibSizes`), and the plots (`plotMDS`,
  `plotMD`, `plotBCV`, `plotQLDisp`, `plotSmear`, `plotSpliceDGE`,
  `plotSplice` return their values; with a Makie backend, `plotMDS!` and
  the other `!` versions draw them).
- Gene-wise computations run on Julia's threads; results do not depend on
  the number of threads.
- Every function is tested against edgeR 5.0.0's output. On simulated data
  and four public RNA-seq data sets every DE call agrees with edgeR's
  (`compare/`).
- Deliberate differences from edgeR, including two edgeR bugs that are not
  copied, are listed in PLAN.md.
