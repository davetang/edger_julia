# EdgeR.jl

A Julia port of [edgeR](https://bioconductor.org/packages/edgeR/), the
Bioconductor package for differential expression analysis of count data
(RNA-seq, ChIP-seq, CRISPR screens and more). It tracks **edgeR 5.0.0
(Bioconductor 3.24)**, and every ported function is tested against output from
that edgeR release.

This is an unofficial port. It is not affiliated with or endorsed by the edgeR
authors.

**Status:** early development. Phase 0 (toolchain and test harness) is done; no
analysis functions are available yet. See [PLAN.md](PLAN.md) for the roadmap.

## Design in brief

- Function names follow edgeR (`normLibSizes`, `glmQLFit`, `topTags`) so the
  [edgeR User's Guide](https://bioconductor.org/packages/release/bioc/vignettes/edgeR/inst/doc/edgeRUsersGuide.pdf)
  maps one-to-one. Keyword arguments use snake_case, because Julia names cannot
  contain dots: `prior.count` becomes `prior_count`.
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
