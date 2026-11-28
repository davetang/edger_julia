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
| Dependencies | stdlib first; SpecialFunctions.jl for distribution tails (`gamma_inc` matches R's `pchisq` to 2e-14 relative down to p = 1e-111); Rmath.jl only if a tail disagrees with R |
| Designs and results | a design is a `Matrix`, or a `DataFrame` whose column names name the coefficients; `DGELRT` wraps its `DGEGLM` and reads its fields through (`lrt.coefficients`); R row names become a `rownames` column in result tables |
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
  log scale. Anything looser needs a comment saying why. Two such cases so
  far: the NB deviance of a near-perfect fit (a small difference of large
  terms, so 1-ulp differences in `log` show at 1e-13 absolute), and optima
  of flat likelihoods found by `optimize()`, such as `prior_df` (an
  objective that agrees with R's to 2e-12 still moves the optimum by 1e-7
  relative; tested at 1e-6, with a test on R's exact inputs to show the
  noise is not a porting error). `glmQLFit`'s own NB dispersion is such an
  optimum too (Brent's method with tolerance 1e-5): it agrees with R's to
  3e-8, and everything downstream of it to 1e-7, so the tests check the QL
  machinery tightly with the dispersion given, and the default fit at 1e-6.
- **`estimateCommonDisp`** maximizes a conditional likelihood that is
  flatter still: `optimize(tol = 1e-6)` on delta (about 0.08) resolves the
  dispersion only to ~1e-5, and pseudo-counts differing by 1e-12 move the
  optimum by ~1e-5. On R's own pseudo-counts Julia's optimum agrees to
  6e-8; the full estimate is tested at 2e-5, and later steps start from R's
  value.
- **R's distribution functions:** `pnorm`, `dnorm` and `qnorm` are R's own
  algorithms and match bit for bit. `pf`, `pt` and `pchisq` call
  SpecialFunctions' incomplete beta and gamma (TOMS 708 and
  DiDonato-Morris, as R does) with R's argument handling: 1e-13 or better.
  Quantiles (`qf`, `qchisq`) use SpecialFunctions' inverses, checked
  against the forward tail and corrected by root finding when they miss:
  about 1e-13. Far log tails use continued fractions; there R itself is off
  by up to 4e-11 (checked in BigFloat), so log-tail tests use 1e-10.
- **Data sets:** the simulated set in `cases/smoke.R`, which includes all-zero
  genes, a gene absent in one group and one dominant gene; cases taken from
  edgeR's own `tests/edgeR-Tests.R`; the edgeR User's Guide workflows on
  simulated data in the vignette and `compare/`; and four public RNA-seq
  data sets (fly, mouse and human; 7 to 101 libraries) in
  `compare/run_public.sh`, where every DE call agrees with edgeR's.
- **Whole analyses:** `compare/run.sh` runs the standard workflows (QL,
  robust QL, TREAT, LRT, robust LRT, classic) in R and Julia on any count
  table and sample sheet and compares every result; it fails if any DE call
  differs. On the vignette's data, the 20,000 x 50 benchmark data and
  four public data sets (`compare/run_public.sh`: pasilla, GSE60450,
  Pickrell, Montgomery and Cheung) every DE call is the same, with p-values
  within 3e-8. (It found that
  `filterByExpr` rejected a `DataFrame` design, now fixed and tested.)
- **The vignette** (`vignettes/edgeR-users.md`) is run by the tests
  (`test/test_vignette.jl`), so its code keeps working;
  `vignettes/render.jl` regenerates its output blocks, and
  `vignettes/edgeR-users.R`, its R version, gives the same numbers.
- **Threads:** `test/test_threads.jl` checks that threaded and serial runs
  give bit-identical results; CI runs the tests with 2 threads.
- **BLAS kernels:** results must not depend on the machine. The tests pass
  with OpenBLAS forced (`OPENBLAS_CORETYPE`) to its Haswell, Zen (AMD,
  as on GitHub's runners), Sandybridge and generic Prescott kernels, and CI
  runs one job on Prescott. This found two things: a likelihood ratio near
  zero is a difference of deviances in the hundreds, so its absolute
  tolerance is 1e-9; and BLAS `ddot`/`daxpy` can round differently
  depending on where a vector sits in memory, so genes with identical data
  got slightly different `camera` statistics and broken ties in
  `use_ranks = TRUE`. `qr_qty`/`qr_qy` now apply Householder reflections in
  plain loops, so identical genes give identical results everywhere (R
  has the same sensitivity through its BLAS). GitHub's CI found a third:
  the QR test compared the part of a rank-deficient QR beyond the rank,
  which is rounding noise (in R too) and unused; it now compares the rest.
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
- Not yet ported: `DGEList` from a data frame with annotation columns;
  `y$design` as a source of the design in `filterByExpr`. (`offset.prior`
  followed later, with the work after v0.1.)

### Phase 2: negative binomial GLM core (done)
- [x] `nbinomDeviance`, `nbinomUnitDeviance` (`compute_nbdev.c`)
- [x] `glmFit` with the one-way and Levenberg fitters of `glm.c`, `predFC`
      (`pred_fc.c`), `getDispersion`; `mglmOneWay`, `mglmLevenberg`,
      `designAsFactor`
- [x] `glmLRT` (coefficients by index or name, contrasts), `topTags`,
      `decideTests`, and R's `p.adjust` as `p_adjust`
- [x] R's LINPACK QR (`dqrdc2`, `qr.qy`) and limma's `nonEstimable`, which
      `glmLRT`'s contrast reparametrization and the design checks depend on
- Agreement with R: identical iteration counts and convergence flags;
  coefficients within 4e-13 relative; LR statistics within 1e-10 absolute;
  p-values within 7e-12 relative. The deviance of a near-perfect fit is a
  small difference of large terms, so 1-ulp differences in `log` can show at
  1e-13 absolute.
- Not yet: `glmFit` on a `DGEGLM`'s `prior.df`; the `nthreads` argument
  (threading uses Julia's threads instead; see "performance").
  `contrastAsCoef` followed in Phase 4.

### Phase 3: dispersion estimation (done, GLM mode)
- [x] `adjustedProfileLik` (`compute_apl.c`, LAPACK sytrf as in edgeR),
      `maximizeInterpolant` (`interpolator.c`, `spline.f`)
- [x] `WLEB` with every trend method; `locfitByCol` (`locfit_lite.c`),
      `loessByCol` (`loess_by_col.c`), `movingAverageByCol`
- [x] `estimateDisp` in GLM mode (a design, or an offset matrix): common,
      trended and tagwise dispersions, `prior_df` estimated or given, weights,
      offset matrices; `.comboGroups` / `.residDF` for exact zeros
- [x] `estimateGLMCommonDisp` (Cox-Reid; `dispCoxReid` with R's
      `Brent_fmin`, `systematicSubset`), `estimateGLMTagwiseDisp`
      (`dispCoxReidInterpolateTagwise`), `getPriorN`
- [x] limma, moved up from Phase 4 because `estimateDisp` needs it:
      `squeezeVar`, `fitFDist` (with natural spline trends: R's `splines::ns`,
      `splineDesign` and `lm.fit` via LINPACK `dqrls`), `fitFDistUnequalDF1`
      (with `loessFit` / `weightedLowess`), `trigammaInverse`, statmod's
      `logmdigamma`, `chooseLowessSpan`
- Agreement with R (8 `estimateDisp` cases): common dispersion within 8e-12,
  trended 4e-11, tagwise 4e-9 relative; `estimateGLMCommonDisp` 2e-9;
  `prior_df` 3e-7 (see "Testing": it is the optimum of a flat likelihood).
- Deferred: `estimateDisp` without a design ("classic" mode, needs
  `equalizeLibSizes` and the conditional likelihood) to Phase 5 (done
  there); its
  `robust` option to Phase 4 (needs `fitFDistRobustly`; done there);
  `estimateGLMTrendedDisp` to Phase 6 (its bin methods jitter with
  `runif()` in `cutWithMinN`, and the power and spline methods need R's
  Nelder-Mead `optim`); the Pearson and deviance methods of
  `estimateGLMCommonDisp` (need R's `uniroot`); unweighted `loessFit` (R's
  `lowess`; done in Phase 4).

### Phase 4: quasi-likelihood (done; milestone v0.1)
- [x] limma: `fitFDistRobustly` (with statmod's `gauss.quad.prob`, R's
      `uniroot`, `approx` and trimmed `mean`), the robust branch of
      `fitFDistUnequalDF1`, robust `squeezeVar`, then
      `estimateDisp(robust = true)`; `contrastAsCoef`, `zscoreT`
- [x] R numerics (`src/rdist.jl`): `pf`, `pt`, `pchisq`, `pnorm`, `dnorm`,
      the F density, `qf`, `qchisq`, `qnorm`, `uniroot`; R's `lowess`
      (also giving limma's unweighted `loessFit`)
- [x] `glmQLFit`, default method: the top-gene Cox-Reid dispersion
      (`coxreid.c`), the Chebyshev bias and variance weights
      (`ql_weights.c`, tables copied by script), adjusted deviances and
      degrees of freedom and the average QL dispersion (`ql_glm.c`, with
      LINPACK hat values and edgeR's Fortran lowess); and `legacy = true`
- [x] `glmQLFTest` with coefficients, contrasts, fold-change thresholds
      (UPSHOT and TREAT, `ftest.c`) and the Poisson bound for legacy fits;
      `glmTreat` (QL and LRT fits, interval and worst-case nulls, legacy)
- [x] End-to-end: the User's Guide quasi-likelihood workflow
      (`filterByExpr`, `normLibSizes`, `estimateDisp(robust = TRUE)`,
      `glmQLFit(robust = TRUE)`, `glmQLFTest` with a contrast, `topTags`,
      `decideTests`, `glmTreat`) gives R's tables
- Agreement with R: with the NB dispersion given, `s2_post` within 3e-12,
  `df_prior` 5e-13, p-values 1e-10, F 2e-11; the default fit (dispersion
  estimated) 3e-8 in the dispersion and 7e-8 downstream; robust prior df
  (`fitFDistRobustly`) to 1e-8 with identical `uniroot` iteration counts.
  On 20,000 genes x 12 libraries `glmQLFit` takes about 0.5 s.
- Moved to Phase 6: `plotQLDisp` (plots). Not ported: `nthreads`,
  `glmQLFit` for `SummarizedExperiment`, the binomial QL functions
  (`binQLFit` and friends, `ql_bin.c`).

### Phase 5: classic pipeline (done)
- [x] Pseudo-counts: `q2qnbinom`, `equalizeLibSizes`, `splitIntoGroups`;
      conditional likelihoods (`condLogLikDerSize`, `condLogLikDerDelta`,
      `commonCondLogLikDerDelta`, `weightedCondLogLikDerDelta`)
- [x] `estimateCommonDisp` (qCML), `estimateTagwiseDisp` (grid with
      moving-average, loess or no trend; per-gene `optimize`),
      `maximizeQuadratic`, and `estimateDisp` without a design (classic mode)
- [x] `exactTest` with the double-tail, deviance (`exact_test_by_dev.c`) and
      small-p rejection regions and the beta approximation for large
      counts; `binomTest` (with R's 2 x 2 `chisq.test` for large totals);
      `DGEExact` with `topTags` and `decideTests`
- [x] R maths in `src/rnmath.jl`, ported from R 4.6's nmath: `lgammafn`,
      `gammafn`, `lgamma1p`, `stirlerr`, `bd0`, `dbinom_raw`, `dnbinom`
      (both parametrizations), `pbinom`; `pgamma` and `qgamma` on the log
      scale (SpecialFunctions plus checking and Newton refinement); `qnorm`
      gained R's expansions for log probabilities below e^-729
- [x] End-to-end: the User's Guide classic workflow (`filterByExpr`,
      `normLibSizes`, `estimateDisp` without a design, `exactTest`,
      `topTags`) gives R's table
- Agreement with R: `lgamma` and the far-tail `qnorm` bit for bit,
  `dnbinom` within 1 ulp; pseudo-counts 1e-12; classic `estimateDisp`
  4e-10 (common) and 1e-9 (tagwise); `exactTest` p-values 1.5e-14 given
  the same dispersions; the User's Guide table 5e-10. `estimateCommonDisp`
  agrees to 5e-6: see "Testing". On 20,000 genes `exactTest` takes 0.9 s
  (R: 1.1 s).

### Phase 6: extras, as needed
- [x] 6a: `goodTuring`, `goodTuringProportions`, `sumTechReps`,
      `thinCounts` (own binomial/multinomial sampler: Julia's random
      numbers, so tested on its properties); `estimateGLMTrendedDisp`
      (`bin.spline`, `bin.loess`, `power`, `spline`; `cutWithMinN`,
      `dispBinTrend`, `dispCoxReidPowerTrend`, `dispCoxReidSplineTrend`),
      the Pearson and deviance methods of `estimateGLMCommonDisp`,
      `estimateGLMRobustDisp` (Pearson and deviance residuals); R's
      Nelder-Mead `optim` and `cut`. The bin methods jitter with `runif()`:
      the tests replay R's draws (`jitter`). Agreement: Nelder-Mead trends
      follow R's path exactly (5e-15), bin trends 2e-8, robust 4e-8.
- [x] 6b: differential splicing. `diffSpliceDGE` and `topSpliceDGE` (LRT
      and QL fits), the newer `diffSplice` for QL fits with its arrowhead
      Levenberg solver (`diffsplice.c`: Schur complement on the shared
      coefficient, exact leave-one-out fits up to `nexons_approx` exons),
      limma's `topSplice` (F, Simes and exon tests), and row subsetting of
      fits (`[.DGEGLM`). Agreement: `diffSpliceDGE` 1e-12, `diffSplice`
      1e-9 (1e-8 downstream of `glmQLFit`'s own dispersion).
      `spliceVariants` (2011, classic dispersions) is not ported: the two
      functions above supersede it. `plotSpliceDGE` waits for the plots.
- [x] 6c: gene set tests. `camera` and `fry` for `DGEList` and `DGEGLM`
      (edgeR's negative binomial z-scores, `zscoreNBinom`, `zscoreDGE`) and
      for matrices (limma's `camera.default` with fixed or estimated
      inter-gene correlation, ranks, array weights; `fry.default` with all
      four `standardize` options), `rankSumTestWithCorrelation`. Agreement:
      z-scores 2e-12, p-values 3e-14. `roast` and `mroast` followed after
      v0.1 (below), and so did `romer`.
- [x] 6d: readers without new dependencies. `readDGE` (one count file per
      library, htseq-count style or with a header) with limma's
      `removeExt`, and `featureCounts2DGEList` reading featureCounts' text
      output and `.summary` file (gene level, simple features, exon level
      with `-f`; extra attributes kept). Tested on files the R script writes
      and reads (for featureCounts, parsed into Rsubread's list).
- [x] 6e: the numbers behind the plots, in core. `plotMDS` (limma's
      `plotMDS.default` and the `DGEList` method: pairwise or common gene
      selection, an `MDS` struct, new dimensions from an `MDS`), `plotMD`
      (`DGEList`, `DGEGLM`, `DGELRT`, `DGEExact`), `plotBCV`,
      `plotQLDisp`, `maPlot` and `plotSmear` (smearing replayable with
      `jitter`), `plotSpliceDGE` and limma's `plotSplice`. Each returns the
      coordinates, highlighted points, titles and axis labels R draws;
      tested by running R's functions with `plot`, `points`, ... replaced
      by recorders. Agreement: about 1e-14 (MDS axes up to sign), 2e-8 for
      `plotQLDisp` downstream of `glmQLFit`'s own dispersion.
- [x] Transcript quantifications (after v0.1): `catchSalmon` and
      `catchRSEM`, with overdispersion from Salmon's bootstrap or Gibbs
      samples and RSEM's Gibbs posteriors, `offset_prior` from the
      effective lengths, and `splitGencodeTxNames`. No new dependencies: a
      small JSON reader for `meta_info.json` and zlib (`Zlib_jll`, part of
      Julia) for `bootstraps.gz`. Tested against edgeR on Salmon and RSEM
      output that the R script writes (edgeR's readr is replaced there by
      a stand-in `read_tsv`; readr's compiled dependencies are not in the
      reference environment): 1e-12.
- [x] Drawing the plots: a Makie package extension (`ext/EdgeRMakieExt.jl`,
      loaded with any Makie backend) adds `plotMDS!`, `plotMD!`, `plotBCV!`,
      `plotQLDisp!`, `plotSmear!`, `plotSpliceDGE!` and `plotSplice!`, which
      draw the values of the core functions into a Makie axis or figure
      position as edgeR draws them. Tested in their own environment
      (`test/makie/`, a separate CI job), since Makie is large: each
      drawing holds the core function's values.
- [ ] Later, only if wanted: kallisto and oarfish readers (HDF5 and
      Parquet: package extensions), the gene-level `catch*Gene` readers
- [ ] Out of scope unless needed: `processAmplicons`, Seurat and
      SummarizedExperiment interop

### After v0.1: performance (done)
- [x] Benchmark against R on 20k genes x 50 samples (`bench/`, results in
      [bench/README.md](bench/README.md)). Single-threaded the totals are
      about the same (EdgeR.jl 16.4 s, edgeR 15.9 s): 1.1-1.4x slower in the
      GLM steps, with identical iteration counts, faster in `normLibSizes`
      and the classic pipeline. Profiling found no hot spot: the per-gene
      Levenberg fits and NB deviances do the same arithmetic as edgeR's C.
      Bounds checks were removed from the innermost loops.
- [x] Multithreading over genes: `foreach_chunk` runs gene-wise loops as
      tasks on Julia's threads (`julia -t N`), with per-chunk workspaces:
      the GLM fits (Levenberg, one-way, starting values), `mglmOneGroup`
      (so `aveLogCPM`), the adjusted profile likelihood (so `estimateDisp`
      and `glmQLFit`'s dispersion), the QL adjusted deviances,
      `q2qnbinom`, `condLogLikDerSize` and the exact tests. On 6 cores the
      pipeline takes 4.2 s against edgeR's 13.8 s with `nthreads = 6`
      (edgeR threads only `glmFit` and `glmQLFit`). Results are bit for bit
      the same for any number of threads (`test/test_threads.jl`; CI runs
      the tests with 2 threads). Two pitfalls found on the way: LAPACK's
      `dorm2r` writes to `A` while it works, so chunks cannot share a QR;
      and a variable assigned both in a function and in a closure inside it
      is one shared variable, so the closures must not reuse names (a scan
      for `Core.Box` in the lowered code checks this).
- [x] Time to first result: a PrecompileTools workload (`src/precompile.jl`)
      caches the common pipelines, cutting the first run of the benchmark
      steps from 53 s of compilation to 2.5 s. Precompiling the package
      takes about 50 s once.

### After v0.1: documentation and comparison (done)
- [x] `vignettes/edgeR-users.md`, "EdgeR.jl for edgeR users": an analysis
      of simulated paired data (`vignettes/data/`, written by
      `make_example.R`) from counts to DE genes, with the edgeR code beside
      the Julia code, a Julia primer for R users, a lookup table of
      functions, and what differs. The tests run its code; its R version,
      `vignettes/edgeR-users.R`, gives the same numbers.
- [x] `compare/`: one command (`compare/run.sh counts.tsv samples.tsv`)
      runs the standard workflows in R and Julia and reports the agreement
      ([compare/README.md](compare/README.md)).
- [x] Release preparation: version 0.1.0, `NEWS.md`, `RELEASING.md`, a
      CompatHelper workflow. Decision (28 Nov 2026): not registered in
      General; installed from the GitHub URL, and a release is a git tag
      (`] add <url>#v0.1.0`). RELEASING.md keeps the registration steps
      for later (they need the repository renamed to `EdgeR.jl`; the name
      passes the registry's edit-distance checks).
- [ ] A documentation site (Documenter.jl) from the docstrings and the
      vignette

- [x] `model_matrix(formula, data)`: R's `model.matrix` for formulas as
      strings, following R's own rules (stats `model.c`: terms sorted by
      order, each factor in a term coded by contrasts or indicators by
      `TermCode`, the first factor of a no-intercept model by indicators),
      with R's column names and order. Tested against `model.matrix` on 34
      formulas: identical names and values. Not supported: ordered factors
      (polynomial contrasts), `^`, `.`, functions other than `factor`.

- [x] `offset_prior` (new in edgeR 5.0): observation-specific
      normalization added to the log library sizes, in `getOffset` (so
      every GLM and dispersion function), `cpm`, `rpkm`, TMM in
      `normLibSizes` (with `renormalize_offset`), `sumTechReps` and
      subsetting. Tested against edgeR on the QL data with a simulated prior
      offset: factors, offsets and CPM to 1e-12, dispersions and tests as
      without it.

- [x] `roast` and `mroast` (limma, with edgeR's methods for `DGEList` and
      `DGEGLM`): rotation gene set tests with every set statistic
      (`mean`, `floormean`, `mean50`, `msq`), gene weights, trended and
      robust priors and limma's chunked rotations. The rotations use
      Julia's random numbers, or `normals`, standard normal deviates to
      use instead: given the `rnorm()` draws R used, the p-values are
      exactly R's (tested on 8 cases).
- [x] `romer` and `topRomer` (limma, with edgeR's count methods): mean-rank
      rotation tests with the `mean`, `floormean` and `mean50` statistics,
      residual shrinkage and array weights, and limma's `propTrueNull`
      (`lfdr`, `mean`, `hist`; not `convest`) and `tmixture.vector`. With
      R's normal deviates the p-values are R's exactly on matrices; from
      counts, z-scores within 1e-12 can move one rotation of a tied mean
      rank.

- [x] `kegga` and `goana` (limma, with edgeR's methods for test results),
      `topKEGG`, `topGO`, `getGeneKEGGLinks`, `getKEGGPathwayNames` (KEGG
      REST, through the `Downloads` standard library), and R's `phyper` and
      `dhyper`. `goana` takes the gene-to-GO annotation as a table (limma
      reads Bioconductor's GO.db and org.*.eg.db packages). Tested against
      limma and edgeR with user-supplied pathway tables: 1e-12; `goana`
      shares the test.
- [x] The trend correction of `kegga` and `goana` (`covariate`,
      `null_prob`, edgeR's `trend`): limma's `goanaTrend` and
      `tricubeMovingAverage`, and Wallenius' noncentral hypergeometric
      distribution, computed from Fog's integral (log-concave after
      t = e^(-d s): Newton for the peak, Gauss-Legendre panels outward)
      instead of porting BiasedUrn. Agrees with BiasedUrn within its
      precision (1e-7; it returns 0 for smaller tails) and with the
      hypergeometric distribution at odds 1 to 1e-13.

### Still open, small
- `DGEList` from a data frame with annotation columns; `y$design` as the
  default design in `filterByExpr`; `glmFit` on a `DGEGLM`'s `prior.df`

## Deviations from edgeR

| Where | edgeR 5.0.0 | This port | Why |
|---|---|---|---|
| `mglmOneGroup` (`glm_one_group_vec`) when Fisher scoring does not converge | returns an uninitialised value: in practice the previous gene's coefficient | returns the last iterate (possibly `NaN` if it diverged) | edgeR's result is undefined; the test compares converged genes and checks both sides fail on the same genes |
| `DGEList`: warning that norm factors don't multiply to one | only warns when their log-sum is above 1e-6 (`abs()` wraps the comparison) | warns in both directions | the evident intent; warnings only |
| Default `group` levels for strings | sorted in the R session's locale | sorted by code point (`"B" < "a"`) | Julia has no locale collation; pass a `CategoricalVector` to fix the order |
| `normLibSizes` RLE when every gene has a zero | `NA` factors | `NaN` factors | Julia has no `NA` for floats |
| `glmFit` (Levenberg) for a gene with no counts | `NA` coefficients | `NaN` coefficients | as above |
| One-way `glmFit` when a group's fit does not converge | uninitialised coefficient, as in `mglmOneGroup` | last iterate | same root cause as the `mglmOneGroup` issue below |
| `glmLRT` comparison for a design without column names | `character(0)` | `nothing` | |
| Numbers in contrast labels | `as.character()` (e.g. `1e+05`) | integers plainly, otherwise 15 significant digits | only affects labels |
| `topTags` when no gene passes `p_value` | an empty `data.frame` | a `TopTags` with an empty table | keeps the return type stable |
| `decideTests` | a one-column `TestResults` matrix; `NA` for missing p-values | a `Vector{Int}` of -1/0/1; 0 for missing p-values | |
| `estimateDisp(trend_method = "none")` with genes below `min_row_sum` | fails: "non-conformable arrays" | works | edgeR sizes the shared likelihood with one row per gene rather than per kept gene |
| `qf`, `qchisq` (TREAT/UPSHOT F statistics, `fitFDistRobustly`) | R's `qbeta`/`qgamma` | SpecialFunctions' inverses, checked and corrected by root finding | R's `qbeta` is not ported; agreement about 1e-13 |
| `qnorm` for `log_p` probabilities below about 1e-300 | AS 241 plus Newton steps (R >= 4.3) | AS 241 only | only reachable through legacy `glmTreat` with enormous statistics |
| Far log tails of `pf` | TOMS 708's log-scale path | continued fraction | ours is the more accurate (checked in BigFloat); differences up to 4e-11 |
| Names of the logFC columns of a multi-contrast test | the contrast matrix's column names | the column names of a `DataFrame` contrast; numbered for a plain matrix | Julia matrices have no column names |
| `glmTreat` with several coefficients | not checked (undefined results) | `ArgumentError` | it tests a single coefficient or contrast |
| `exactTest(rejection_region = "smallp")` with unequal group sizes | every gene gets the smallest p-value (`min(pvals, 1)`) | each gene's own p-value (`pmin`) | edgeR's intent; tested against R with that line patched |
| `decideTests` on an `exactTest` result | 0/1 only, and `lfc` makes everything 0 (it looks for `object$dispersion`, which a `DGEExact` lacks) | -1/0/1 with the `lfc` threshold, as for `glmLRT` | edgeR's intent; tested against R with `dispersion` set on the object |
| `exactTest` when the second group has no libraries | not caught (it checks `n1` twice) | `ArgumentError` | |
| `estimateDisp` with no replication or no residual df | scalar `NA` dispersions | `NaN` (common) and `NaN` vectors | keeps the field types |
| Derivatives of the conditional likelihood (`der = 1, 2`) | R's `digamma`/`trigamma` | SpecialFunctions' | agree to ~1e-12; not used by the default methods |
| `qgamma` (in `q2qnbinom`) | R's AS 91 with Newton steps | SpecialFunctions' inverse, checked, then Newton steps on the log scale | agreement about 1e-14 |
| `cutWithMinN` (`estimateGLMTrendedDisp` bin methods) | jitters with R's `runif()` | jitters with Julia's RNG, or with uniforms passed as `jitter` | random either way; `jitter` reproduces R |
| `thinCounts` | R's `rbinom`/`rmultinom` | the same distributions from Julia's RNG (`rng`) | |
| `dispDeviance` / `dispPearson` with `AveLogCPM` given and genes below `min.row.sum` | `dispDeviance` does not drop the filtered genes from `AveLogCPM` | both drop them | only matters with `subset` at most half the genes (over 20,000 genes by default) |
| `estimateGLMRobustDisp(residual.type = "anscombe")` | numerical integration (`integrate`) | not ported (`ArgumentError`) | |
| `sumTechReps` on a matrix | the summed matrix, with IDs as column names | `(counts, ids)` | Julia matrices have no column names |
| `diffSplice` for a gene whose exons are all zero | the null deviance is left uninitialised in `fit_diff_splice_mat` | `NaN` | edgeR's value is undefined |
| `diffSplice` results | a limma `MArrayLM` with one-column matrices | a `DiffSplice` struct with vectors | `topSplice` is ported for it |
| Gene sets for `camera` and `fry` | a list (names optional) | one set, or `name => set` pairs, a NamedTuple or a Dict (sorted by name) | Julia has no ordered named list in Base |
| `camera`/`fry` tables | set names as row names; `PValue.Mixed`, `FDR.Mixed` | a `rownames` column; `PValue_Mixed`, `FDR_Mixed` | as for the other tables |
| `readDGE` with a data frame of targets and no `labels` | library names are the data frame's row names (usually `1`, `2`, ...) | the file names without their common extension, as for a vector of files | Julia data frames have no row names |
| `featureCounts2DGEList` | converts Rsubread's `featureCounts()` list, including junction counts | reads featureCounts' text output and summary file; no junction counts | no Rsubread in Julia; the conversion after parsing follows edgeR |
| Exon order in `featureCounts2DGEList` (`-f` counts) | gene IDs and chromosomes sorted in the R session's locale | by code point | as for `group` levels; the same in the C locale the references use |
| Plot functions (`plotMDS`, `plotMD`, `plotBCV`, `plotQLDisp`, `plotSmear`, `plotSpliceDGE`, `plotSplice`) | draw the plot (`plotMDS` returns an `MDS` when `plot = FALSE`) | return what would be drawn, as named tuples (an `MDS` for `plotMDS`); the same names with `!` draw it with Makie, into an axis or figure position given first | drawing needs a plotting package, loaded only by users who want it |
| Design formulas | formula objects, `model.matrix()` | `model_matrix("~ a + b", data)`, the formula as a string | Julia has no R formulas; StatsModels.jl's `@formula` codes and names columns differently from R |
| `model_matrix` factor levels for strings | sorted in the session's locale | sorted by code point | as for `group` levels; give a categorical vector to set the order |
| TMM (`normLibSizes`) with `offset.prior` and all-zero genes | the genes are removed from the counts but not from the library-size matrix, so rows are misaligned | removed from both | edgeR's intent; with no all-zero genes the results are the same |
| `normLibSizes(renormalize.offset = TRUE)` | converts the offset to `offset.prior` but keeps the offset, which still takes precedence in `getOffset`, so the new factors are not used | drops the offset | the documented intent |
| `catchSalmon`, `catchRSEM` results | extra components of the `DGEList` (`y$overdispersion.prior`, `y$resample.type`, `y$divided.counts`, `y$other$effective.length`) | `y.other["overdispersion_prior"]`, `["resample_type"]`, `["divided_counts"]`, `["effective_length"]` | a Julia `DGEList` has fixed fields, plus `other` for such components |
| `catchSalmon` when `meta_info.json` has no `samp_type` | fails (`ResampleType[j] <- NULL`) | `"bootstrap"` | edgeR's intent (it tests `ResampleType` instead of `Type`) |
| `roast`, `mroast` rotations | R's `rnorm()` | Julia's random numbers (`rng`), or the deviates in `normals` | random either way; `normals` reproduces R's p-values exactly |
| `goana` annotation | Bioconductor's GO.db and org.*.eg.db packages (`species`) | a table, `gene_go` (gene IDs, GO IDs with ancestors, ontologies), and optional `go_terms` | Julia has no such packages |
| Wallenius' noncentral hypergeometric test (`goana`, `kegga` with `covariate`, `null.prob` or `trend`) | BiasedUrn, to a precision of 1e-7; tails below it are 0 | computed from Fog's integral to near double precision | the same p-values within BiasedUrn's precision; tiny p-values are not 0 |
| `plotMDS(method = "bcv")` | the older BCV distance, scheduled for removal | not ported (`ArgumentError`) | |
| `plotMDS` coordinates | eigenvectors as LAPACK returns them | the same, but an axis may come out flipped | the sign LAPACK gives an eigenvector can change with last-bit rounding (different OpenBLAS kernels); tested up to sign |
| `plotSmear` axis label for a `DGEList` | `"logFC : B-A "` (trailing space from `paste=""`) | `"logFC : B-A"` | |
| `nthreads` (`glmFit`, `glmQLFit`, `aveLogCPM`, ...) | an argument, default 1; OpenMP threads in the C code of those functions | not an argument: every gene-wise loop uses Julia's threads (`julia -t N`), including `estimateDisp` and the exact tests | results do not depend on the number of threads |
| `plotSpliceDGE`, `plotSplice` with an unknown `geneid` | not caught (`which(...)[1]` is `NA`, so `length()` is 1); fails later | `ArgumentError` | |

## Upstream issues found while porting

Worth reporting to the edgeR maintainers:

- `glm_one_group_vec` (`src/glm.c`) leaves `*beta` unset when the iteration
  hits `maxit`, so `mglmOneGroup` returns the previous gene's coefficient for
  non-converged genes (reproduced with `coef.start = -8` on the simulated
  data: 7 of 200 genes). `fit_one_way_mat`, used by `glmFit` for one-way
  designs, reads the same unset value, though with `maxit = 250` it is rarely
  reached.
- `normLibSizes.default` with `offset.prior`: all-zero rows are removed from
  `x` but not from `lib.size.matrix`, so later rows are misaligned (R warns
  "longer object length is not a multiple of shorter object length").
- `normLibSizes.DGEList(renormalize.offset = TRUE)` adds `offset.prior` but
  leaves `offset` in place; `getOffset` returns the offset first, so the new
  normalization factors are not used downstream (the documentation says
  the offset is converted).
- `cpm` documentation: "an ordinary offset matrix ... will be row-mean
  corrected and treated as a prior offset matrix", but `cpm.default` uses
  `exp(offset)` as the library sizes, uncorrected. The port follows the
  code.
- `sumTechReps.DGEList` with both `offset` and `offset.prior` warns that the
  latter "will be ignored", then averages it anyway. The port does the
  same.
- `catchSalmon`: `if(is.null(ResampleType)) Type <- "bootstrap"` tests the
  wrong variable (`ResampleType` is never NULL), so a `meta_info.json`
  without `samp_type` stops with "replacement has length zero" instead of
  defaulting to bootstrap samples.
- limma `.roastEffects` with `set.statistic = "msq"` and gene weights
  replaces `gene.weights` by `sqrt(abs(gene.weights))` inside the loop over
  rotation chunks, so with more than 1000 rotations later chunks use
  `|w|^(1/4)`, `|w|^(1/8)`, ... (the port follows limma, so its p-values
  match).
- limma `.roastEffects`: when only some genes have finite `df.prior`, the
  rotated variances of the others are left as the residual variances
  rather than set to `var.prior`. The port follows limma.
- limma `mroast` takes an `adjust.method` argument but always computes the
  FDRs with `method = "BH"`.
- `DGEList.default`: `abs(sum(log(norm.factors)) > 1e-6)` takes `abs()` of
  the comparison, so factors whose product is below one never warn.
- `estimateDisp.default` with `trend.method = "none"`: `m0` is built with
  `ntags` rows but `loglik` has only the genes passing `min.row.sum`, so
  `WLEB` fails with "non-conformable arrays" whenever any gene is filtered
  (reproduced on the simulated data, which has 5 such genes).
- `estimateDisp.DGEList`: `if(is.null(design) && !is.null(d$design)) y$design
  <- y$design` assigns `y$design` to itself (presumably `d$design` was meant).
- `dispCoxReidInterpolateTagwise`: the `Recall()` for genes passing
  `min.row.sum` does not pass `grid.range` on, so a non-default grid range
  applies only when no gene is filtered.
- `exactTestBySmallP` ends with `min(pvals, 1)` instead of `pmin(pvals,
  1)`, so `exactTest(..., rejection.region = "smallp")` with unequal group
  sizes gives every gene (with counts) the same, smallest p-value
  (reproduced on the simulated data with groups of 2 and 4: one p-value,
  1.4e-8, for all 198 genes).
- `.decideTestsDGE` takes the fold changes from `table$logFC` only when
  `object$dispersion` is set; a `DGEExact` has none, so `decideTests` on an
  `exactTest` result reads the missing `logOR` column and treats it as an
  F-test: up and down genes both become 1 ("Sig"), and any `lfc > 0` makes
  every gene 0 (on the simulated data: 24 "Sig" instead of 20 up and 4
  down).
- `exactTest`: the check for the second group repeats `if(n1==0)` (and its
  message lacks a space), so a second group with no libraries is not caught.
- `dispDeviance`: `AveLogCPM`, when supplied (as `estimateGLMCommonDisp`
  always does), is not subset with the genes removed by `min.row.sum`, so
  `systematicSubset` would pick misaligned genes; and the end points are
  checked at dispersions `interval^4` (0 and 256) while the root is sought
  between `interval` (0 and 4).
- `fit_diff_splice_mat` (`diffSplice`): for a gene with all-zero exons,
  `fit_splice_leven_vec` returns without setting the null deviance, so the
  gene's likelihood ratio uses an uninitialised value.
- `dispBinTrend`: when every gene is zero it calls `return()` with two
  arguments, which is an error in R.
- `plotMD.DGEGLM` masks fold changes by `weights[, column]`, but `column`
  counts coefficients (its default is the last one) while the weights have
  one column per library. The port follows edgeR.
- `plotSmear` builds its y-axis label with `paste(..., paste="")` (meant as
  `sep=""`), which appends a stray space.
- `plotSpliceDGE` (and limma's `plotSplice`): `i <- which(...)[1]; if(!length(i))`
  never fires, since `which()[1]` is `NA` when nothing matches; an unknown
  `geneid` fails later with an unrelated error.
- limma `removeExt` checks that every name contains `sep` with `grep(sep, x)`,
  i.e. as a regular expression, before protecting it: with the default `"."`
  the check passes for any non-empty name. Harmless, since the extension
  comparison that follows uses the protected pattern. The port follows limma.
- limma `fitFDistUnequalDF1` (minor, error messages only): an NA covariate
  stops with "prior.weights contain NA values", and wrong-length
  `prior.weights` with "x and covariate are different lengths".
