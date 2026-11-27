# Benchmarks

EdgeR.jl against edgeR 5.0.0 on simulated data: 20,000 genes x 50 libraries
(two groups of 25 crossed with five batches; 10% of genes differentially
expressed), of which `filterByExpr` keeps 16,526. The GLM design is
`~batch + group` (6 coefficients); the classic pipeline compares the two
groups.

```sh
micromamba run -n edger-ref Rscript bench/make_data.R   # writes bench/data/counts.bin
micromamba run -n edger-ref Rscript bench/bench.R 1     # edgeR, nthreads = 1
micromamba run -n edger-ref Rscript bench/bench.R 6     # edgeR, nthreads = 6
julia --project=. -t 1 bench/bench.jl
julia --project=. -t 6 bench/bench.jl
```

Each step is timed three times and the fastest is reported (Julia also
reports its first run, which includes any compilation left after
precompilation). `make_data.R` also writes the data as `counts.tsv` and
`samples.tsv`, so that `compare/run.sh bench/data/counts.tsv
bench/data/samples.tsv` checks the results of the same steps against edgeR
(every DE call agrees; see [compare/README.md](../compare/README.md)).

## Results

Intel Core i5-8500 (6 cores), R 4.6.2 with OpenBLAS 0.3.34, Julia 1.13.4,
28 Nov 2026. Seconds; both implementations call the same DE genes (1732 at
FDR 0.05).

| Step | edgeR, 1 thread | EdgeR.jl, 1 thread | edgeR, `nthreads = 6` | EdgeR.jl, 6 threads |
|---|---:|---:|---:|---:|
| `DGEList` + `normLibSizes` | 0.71 | 0.23 | 0.71 | 0.21 |
| `filterByExpr` | 0.017 | 0.010 | 0.017 | 0.010 |
| `estimateDisp` | 5.89 | 7.17 | 5.90 | 1.74 |
| `glmQLFit` | 1.83 | 2.05 | 0.71 | 0.56 |
| `glmQLFTest` | 0.065 | 0.089 | 0.036 | 0.037 |
| `glmQLFit(legacy = TRUE)` | 0.63 | 0.69 | 0.22 | 0.19 |
| `glmFit` | 0.61 | 0.68 | 0.20 | 0.17 |
| `glmLRT` | 0.060 | 0.082 | 0.035 | 0.032 |
| `topTags` (all genes) | 0.004 | 0.003 | 0.004 | 0.003 |
| `estimateDisp` (classic) | 4.20 | 3.51 | 4.07 | 0.87 |
| `exactTest` | 1.92 | 1.84 | 1.89 | 0.38 |
| **Total** | **15.9** | **16.4** | **13.8** | **4.2** |

- Single-threaded, the totals are about the same: EdgeR.jl is 1.1-1.4x
  slower in the GLM steps (the Levenberg iterations, which both do alike:
  the same iteration counts, gene by gene) and faster in `normLibSizes` and
  the classic pipeline.
- edgeR's `nthreads` covers `glmFit` and `glmQLFit`; EdgeR.jl threads every
  gene-wise loop, including `estimateDisp` and the exact tests, and gets
  about 4x on 6 cores.
- Results are identical for any number of threads (`test/test_threads.jl`).
- Time to first result: precompilation caches the common pipelines, so a
  new session runs the whole list above on a small data set in about 2.5 s
  (53 s without the precompile workload).
