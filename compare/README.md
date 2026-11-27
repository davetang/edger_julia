# Comparing EdgeR.jl with edgeR

`run.sh` runs the standard edgeR workflows twice on the same data, in R
with edgeR and in Julia with EdgeR.jl, and reports how closely every result
agrees. Use it to check EdgeR.jl on your own data before relying on it.

```sh
compare/run.sh                                  # the vignette's example data
compare/run.sh my_counts.tsv my_samples.tsv     # your data
```

It needs R with edgeR (ideally 5.0.0, the version EdgeR.jl tracks) and
Julia. `RSCRIPT` and `JULIA` name the commands if they are not `Rscript`
and `julia` on your `PATH`:

```sh
RSCRIPT="micromamba run -n edger-ref Rscript" compare/run.sh    # this repository's R environment
```

## Input

Two tab-separated files with a header line, in the formats of
`vignettes/data/`:

- **counts**: gene IDs in the first column, then one column of counts per
  library.
- **samples**: one row per library, in the order of the count columns; the
  library names in the first column, a `group` column, and optionally other
  columns (batch, patient, ...).

The design is `~ <other columns> + group`, every column a factor with its
levels in alphabetical order, as `model.matrix` builds it in R. The tests
are for the last coefficient (the last group level against the first); the
exact test compares the first two group levels. Use ASCII names for levels,
so that R and Julia sort them alike.

## What is run

After `filterByExpr(y, design)`, `normLibSizes` and `estimateDisp(y,
design)` (and with `robust = TRUE`):

| Workflow | Calls |
|---|---|
| quasi-likelihood | `glmQLFit` and `glmQLFTest` |
| robust quasi-likelihood | `glmQLFit(robust = TRUE)` and `glmQLFTest` |
| TREAT | `glmTreat(lfc = log2(1.5))` on the QL fit |
| likelihood ratio | `glmFit` and `glmLRT` |
| likelihood ratio, robust | the same with robust dispersions |
| classic | `estimateDisp` without a design, `exactTest` |

## The report

The example data give:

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
```

- **DE edgeR**, **DE Julia**: genes at FDR < 0.05 (Benjamini-Hochberg).
- **differ**: genes called DE by one and not the other.
- **top 100**: how many genes the two lists of the 100 smallest p-values
  share.
- **logFC**, **stat** (F or LR), **PValue**: the largest difference over all
  genes, relative for values above 1 and absolute below (relative
  differences of values near zero mean little).

The script exits with status 1 if the genes kept by `filterByExpr` or any
DE call differ.

On the benchmark data (20,000 genes x 50 libraries, `bench/make_data.R`,
then `compare/run.sh bench/data/counts.tsv bench/data/samples.tsv`) every
DE call is the same too: 1733, 1733, 1378, 1714, 1713 and 1700 DE genes,
p-values within 3e-8.

## Public data sets

`compare/public_data.R` downloads four public RNA-seq data sets (from
Bioconductor's data packages and GEO; nothing is installed) and
`compare/run_public.sh` runs the comparison on each:

```sh
compare/run_public.sh        # reports in compare/public/<name>/report.txt
```

| Data set | Libraries | Design | Genes tested | DE genes: QL / TREAT / LRT / exact | Calls that differ | Largest p-value difference |
|---|---:|---|---:|---|---:|---:|
| pasilla: Drosophila, pasilla knock-down (Brooks et al. 2011) | 7 | `~ type + condition` | 8,066 | 1153 / 160 / 1434 / 897 | 0 | 4e-9 |
| GSE60450: mouse mammary gland (Fu et al. 2015) | 12 | `~ celltype + stage` | 15,435 | 5141 / 1497 / 5579 / 97 | 0 | 2e-9 |
| Pickrell: human cell lines, 69 individuals (Pickrell et al. 2010) | 69 | `~ sex` | 18,189 | 74 / 20 / 81 / 81 | 0 | 2e-8 |
| Montgomery and Cheung: human cell lines, two studies (2010) | 101 | `~ study + sex` | 6,307 | 37 / 6 / 23 / 36 | 0 | 2e-8 |

Every DE call is the same in every workflow (robust variants included).
Tested 28 Nov 2026: EdgeR.jl 0.1.0-DEV on Julia 1.13.4, edgeR 5.0.0 on R
4.6.2.

## Why the numbers are not identical

EdgeR.jl follows edgeR's code operation by operation, so most results agree
to the last few bits. The differences that remain come from iterative
optimisers that stop within their tolerance at slightly different points:
`glmQLFit`'s own dispersion estimate (Brent's method, tolerance 1e-5) and
the dispersion in the classic pipeline (`optimize`, tolerance 1e-6), with
everything downstream of them. They are far below anything that changes a
conclusion.
