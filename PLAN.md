# Porting plan

The goal is a pure-Julia port of edgeR that gives the same answers as R. The
target is **edgeR 5.0.0 / limma 4.0.0 / Bioconductor 3.24 / R 4.6**. The pins
are in `setup.sh`; `vendor/` holds the unpacked sources for reading while
porting.

## What is being ported

- **R code:** about 11.3k lines in 130 files. edgeR has 166 S3 methods; Julia
  multiple dispatch replaces them (for example a method on a `DGEList` plus a
  method on a plain matrix).
- **C and Fortran code:** about 12.5k lines, called from 35 `.Call` entry points. The numerical
  core is `glm.c` (Levenberg-damped NB fitting), `compute_apl.c` (Cox-Reid
  adjusted profile likelihood), `interpolator.c`, `locfit_lite.c`,
  `loess_by_col.c`, `ql_*.c`, `binomial.c`, `exact_test_by_dev.c` and
  `good_turing.c`, plus Fortran `lowess.f` and `spline.f`. `R_exports.c` and
  `object.c` only connect C to R and are not ported. `R_process_hairpin_reads.c`
  (1.6k lines, used by `processAmplicons`) is out of scope.
- **limma functions edgeR needs:** `squeezeVar`, `fitFDist`,
  `fitFDistRobustly`, `zscoreT`, `zscoreGamma`, `loessFit`, `contrastAsCoef`,
  `nonEstimable`/`is.fullrank`, `decideTests`, and later `camera`, `fry` and
  `roast`.
- **R stats internals that must match R, not just a Julia equivalent:**
  `optimize` (Brent's fmin), `optim` (Nelder-Mead, in the spline and power
  dispersion trends), `uniroot` (zeroin), `integrate` (robust dispersion),
  `approxfun`, `lowess` and `p.adjust`.

## Decisions

| Topic | Decision |
|---|---|
| Function names | edgeR's own (`glmQLFit`, `normLibSizes`) |
| Argument, field and column names | edgeR's with `.` replaced by `_` (`prior.count` → `prior_count`, `lib.size` → `lib_size`); names without dots stay as they are (`refColumn`, `AveLogCPM`) |
| Core API | functions take plain matrices (counts, design, offset, weights); `DGEList` is a convenience wrapper |
| `CompressedMatrix` | not exported; an internal `ExpandedMatrix` view (`expand()`) accepts a scalar, vector or matrix wherever edgeR does |
| Tables and factors | DataFrames.jl for `samples`, `genes` and result tables; CategoricalArrays.jl for `group`, so level order behaves like an R factor |
| Design matrices | a plain `Matrix`; an optional formula interface later, coding factors like R's `model.matrix` |
| Plots, file readers | optional package extensions (Makie, HDF5, ...), so the core stays light |
| Dependencies | stdlib first; then SpecialFunctions/Distributions; Rmath.jl only if distribution tails disagree with R |
| Order | quasi-likelihood pipeline (phases 2–4) before the classic `exactTest` pipeline |
| Licence | GPL-2.0-or-later, like edgeR |
| Hosting | GitHub (`davetang/edger_julia`), CI on GitHub Actions |
| Platforms | development on Linux (`setup.sh`); the package itself is pure Julia |

## Porting rules

1. **Faithful first.** Port each algorithm as written: same starting values,
   convergence tests, iteration limits and special cases. A faster rewrite
   comes later, and only if the reference tests still pass.
2. **Every ported function has a reference test.** A case script in
   `test/reference/cases/` runs edgeR; the Julia test compares against its
   output.
3. **Each ported file records its origin.** A header names the edgeR source
   file(s) and keeps the original author and date comments, then
   `# SPDX-License-Identifier: GPL-2.0-or-later`.
4. **Match R's arithmetic where it is cheap.** Sums done in edgeR's R code
   (`sum`, `mean`, `colSums`, which R accumulates in long double) use the
   compensated `rsum`; loops in edgeR's C code stay plain sequential loops.
   R's type-7 `quantile`, `median`, `rank` and `hat` have ports in
   `src/utils.jl`.
5. **Record intentional differences.** When the port deliberately differs from
   R (an R bug, R-specific input handling), list it under "Deviations" below
   and test the Julia behaviour on its own terms.

## Testing

- `test/reference/make_refs.R` runs each case script in `test/reference/cases/`
  and writes text files to `test/reference/data/<case>/`. The format is
  described in `test/reference/helpers.R`. Doubles are written with 17
  significant digits, so they round-trip exactly. NA and NaN stay distinct.
  Regenerating is deterministic: the same R and edgeR versions give
  byte-identical files.
- The data files are committed, so the Julia tests and CI need no R.
  `test/reftools.jl` reads them (`ref(case, name)`) and compares
  (`close_to_ref`), logging the worst mismatching element on failure.
- **Tolerances** (relative): `RTOL_EXACT = 1e-12` for closed-form results,
  `RTOL_ITER = 1e-8` for iterative ones. Very small p-values are compared on a
  log scale. Anything looser needs a comment saying why.
- **Data sets:** the simulated set in `cases/smoke.R`, which includes all-zero
  genes, a gene absent in one group and one dominant gene; cases taken from
  edgeR's own `tests/edgeR-Tests.R`; later, one small real data set and the
  edgeR User's Guide workflows.
- **Edge cases to cover as functions arrive:** no replicates, a single group,
  zero-count libraries, near-Poisson dispersion, weights, matrix offsets,
  non-full-rank designs.
- **Randomness:** R and Julia random number generators give different draws.
  Functions that use them (`thinCounts`, `roast`, `.zscoreNBinomRandomized`) either take
  R's draws as input in tests, or are tested on statistical properties only.

## Phases

### Phase 0: toolchain and harness (done)
- [x] `setup.sh`: Julia 1.13.4 (checksum-pinned) in `~/julia`; micromamba env
      `edger-ref` with R 4.6, plus statmod 1.5.2, limma 4.0.0 and edgeR 5.0.0
      built from checksum-pinned source
- [x] Package skeleton, GPL-2 `LICENSE`, README with credits and citation
- [x] Reference writer (R) and reader/comparer (Julia), with a smoke case that
      exercises the format, and CI on Julia 1.10 and the latest release

### Phase 1: data containers and normalisation (done)
- [x] `DGEList` (counts, samples with group, lib_size and norm_factors, gene
      annotation), subsetting, `getOffset`, `getNormLibSizes`
- [x] `cpm`, `rpkm`, `aveLogCPM`, `addPriorCount` (`compute_cpm.c`,
      `add_prior_count.c`)
- [x] `mglmOneGroup` (`glm.c`), moved up from Phase 2 because `aveLogCPM`
      needs it
- [x] `normLibSizes` / `calcNormFactors`: TMM, TMMwsp, RLE, upperquartile, none
- [x] `filterByExpr`, including the presets added in edgeR 5.0
- Agreement with R: mostly bit-identical; the largest relative difference is
  7e-16 (RLE factors).
- Not yet ported: `offset.prior` (new in edgeR 5.0, in `getOffset`, `cpm`,
  `rpkm` and `normLibSizes`); `DGEList` from a data frame with annotation
  columns; `y$design` as a source of the design in `filterByExpr`.

### Phase 2: negative binomial GLM core
- [ ] `nbinomDeviance` and unit deviances (`compute_nbdev.c`)
- [ ] `mglmOneWay`, `mglmLevenberg`, `glmFit` (`glm.c`)
- [ ] `glmLRT`, `topTags` (with `p.adjust` methods), `decideTests`
- [ ] `designAsFactor`, `nonEstimable`, `contrastAsCoef` (limma)

### Phase 3: dispersion estimation
- [ ] `adjustedProfileLik` (`compute_apl.c`), `maximizeInterpolant`
      (`interpolator.c`, `spline.f`)
- [ ] `WLEB`, `locfitByCol` (`locfit_lite.c`), `loessByCol` (`loess_by_col.c`),
      `dispBinTrend`, `dispCoxReid`
- [ ] `estimateDisp`, `estimateGLMCommonDisp`, `estimateGLMTrendedDisp`,
      `estimateGLMTagwiseDisp`
- [ ] R's `optimize` (Brent fmin) and limma `loessFit`/`weightedLowess` as
      needed

### Phase 4: quasi-likelihood (milestone v0.1)
- [ ] limma: `squeezeVar`, `fitFDist`, `fitFDistRobustly`, `zscoreT`
- [ ] `glmQLFit`: the default method (`legacy = false`: adjusted deviances,
      `compute_adj_vec`, `compute_ave_qd`, `ql_*.c`) and `legacy = true`
- [ ] `glmQLFTest`, `glmTreat`, `plotQLDisp` data
- [ ] End-to-end check: the User's Guide quasi-likelihood workflow gives the
      same `topTags` table as R

### Phase 5: classic pipeline
- [ ] `estimateCommonDisp` (qCML), `equalizeLibSizes`, `q2qnbinom`,
      `splitIntoGroups`
- [ ] `estimateTagwiseDisp`, `exactTest` (double-tail, deviance, small-p
      variants; `exact_test_by_dev.c`), `binomTest`

### Phase 6: extras, as needed
- [ ] `diffSpliceDGE`, `spliceVariants`
- [ ] Gene-set tests: `camera`, `fry`, `roast`
- [ ] `estimateGLMRobustDisp`, `goodTuring`, `sumTechReps`, `thinCounts`
- [ ] Readers: Salmon, kallisto, featureCounts (package extensions)
- [ ] Plots: `plotMDS`, `plotMD`, `plotBCV`, `plotQLDisp`, `plotSmear`
      (Makie extension)
- [ ] Out of scope unless needed: `processAmplicons`, Seurat and
      SummarizedExperiment interop, `goana`/`kegga`

### After v0.1: performance
- [ ] Benchmark against R on about 20k genes x 50 samples
- [ ] Multithreading over genes (edgeR 5 has `nthreads` in the GLM,
      dispersion and QL code)

## Deviations from edgeR

| Where | edgeR 5.0.0 | This port | Why |
|---|---|---|---|
| `mglmOneGroup` (`glm_one_group_vec`) when Fisher scoring does not converge | returns an uninitialised value: in practice the previous gene's coefficient | returns the last iterate (possibly `NaN` if it diverged) | edgeR's result is undefined; the test compares converged genes and checks both sides fail on the same genes |
| `DGEList`: warning that norm factors don't multiply to one | only warns when their log-sum is above 1e-6 (`abs()` wraps the comparison) | warns in both directions | the evident intent; warnings only |
| Default `group` levels for strings | sorted in the R session's locale | sorted by code point (`"B" < "a"`) | Julia has no locale collation; pass a `CategoricalVector` to fix the order |
| `normLibSizes` RLE when every gene has a zero | `NA` factors | `NaN` factors | Julia has no `NA` for floats |

## Upstream issues found while porting

Worth reporting to the edgeR maintainers:

- `glm_one_group_vec` (`src/glm.c`) leaves `*beta` unset when the iteration
  hits `maxit`, so `mglmOneGroup` returns the previous gene's coefficient for
  non-converged genes (reproduced with `coef.start = -8` on the simulated
  data: 7 of 200 genes).
- `normLibSizes.default` with `offset.prior`: all-zero rows are removed from
  `x` but not from `lib.size.matrix`, so later rows are misaligned (R warns
  "longer object length is not a multiple of shorter object length").
- `DGEList.default`: `abs(sum(log(norm.factors)) > 1e-6)` takes `abs()` of
  the comparison, so factors whose product is below one never warn.
