#!/bin/sh
# Run the standard edgeR workflows in R and in EdgeR.jl on the same data and
# report how closely the results agree (see compare/README.md).
#
#   compare/run.sh [counts.tsv samples.tsv]
#
# Without arguments, the vignette's example data. RSCRIPT and JULIA name
# the commands to use (default Rscript and julia), for example
# RSCRIPT="micromamba run -n edger-ref Rscript".
#
# SPDX-License-Identifier: GPL-2.0-or-later
set -e
here=$(cd "$(dirname "$0")" && pwd)
counts=${1:-$here/../vignettes/data/counts.tsv}
samples=${2:-$here/../vignettes/data/samples.tsv}
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
${RSCRIPT:-Rscript} "$here/edger.R" "$counts" "$samples" "$out"
${JULIA:-julia} --project="$here/.." -t auto "$here/compare.jl" "$counts" "$samples" "$out"
