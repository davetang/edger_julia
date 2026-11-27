#!/usr/bin/env Rscript
# Simulated data for the benchmarks: 20,000 genes x 50 libraries in two groups
# of 25, crossed with five batches. Writes bench/data/counts.bin (32-bit
# integers, column-major), read by bench.R and bench.jl, and the same as
# counts.tsv and samples.tsv for compare/run.sh.
#
#   micromamba run -n edger-ref Rscript bench/make_data.R
#
# SPDX-License-Identifier: GPL-2.0-or-later

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
dir.create(file.path(here, "data"), showWarnings = FALSE)

set.seed(20241)
ngenes <- 20000L
nlib <- 50L
group <- rep(1:2, each = 25L)
batch <- rep(1:5, 10L)
lib_size <- runif(nlib, 1e7, 3e7)
abundance <- rgamma(ngenes, shape = 0.3, rate = 1)
abundance <- abundance / sum(abundance)
trend <- 0.02 + 0.3 / sqrt(abundance * 2e7 / 100 + 1)
disp <- trend * 10 / rchisq(ngenes, df = 10)
fold <- matrix(1, ngenes, nlib)
de <- sample(ngenes, 2000L)
fold[de, group == 2] <- rep(2^sample(c(-1.5, -1, 1, 1.5), 2000L, replace = TRUE), 25L)
batch_fx <- c(0.8, 1, 1.2, 0.9, 1.1)[batch]
mu <- outer(abundance, lib_size) * fold * matrix(batch_fx, ngenes, nlib, byrow = TRUE)
counts <- matrix(rnbinom(ngenes * nlib, mu = mu, size = 1 / disp), ngenes, nlib)
storage.mode(counts) <- "integer"
writeBin(as.vector(counts), file.path(here, "data", "counts.bin"), size = 4L)
# The same as tables, for compare/run.sh
write.table(data.frame(GeneID = paste0("g", seq_len(ngenes)), counts), file.path(here, "data", "counts.tsv"),
	sep = "\t", quote = FALSE, row.names = FALSE, col.names = c("GeneID", paste0("s", seq_len(nlib))))
write.table(data.frame(sample = paste0("s", seq_len(nlib)), batch = batch, group = c("A", "B")[group]),
	file.path(here, "data", "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", ngenes, "x", nlib, "counts; total", sum(as.numeric(counts)), "\n")
