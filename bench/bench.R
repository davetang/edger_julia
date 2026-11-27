#!/usr/bin/env Rscript
# Time the main edgeR pipelines on bench/data/counts.bin (bench/make_data.R).
# Each step is timed `reps` times and the fastest elapsed time reported.
#
#   micromamba run -n edger-ref Rscript bench/bench.R [nthreads]
#
# SPDX-License-Identifier: GPL-2.0-or-later

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
nthreads <- as.integer(c(commandArgs(trailingOnly = TRUE), "1")[1])
suppressPackageStartupMessages(library(edgeR))

ngenes <- 20000L
nlib <- 50L
counts <- matrix(readBin(file.path(here, "data", "counts.bin"), "integer", n = ngenes * nlib, size = 4L), ngenes, nlib)
group <- factor(rep(c("A", "B"), each = 25L))
batch <- factor(rep(1:5, 10L))
design <- model.matrix(~batch + group)
reps <- 3L

timeit <- function(name, f) {
	best <- Inf
	for(i in seq_len(reps)) {
		gc()
		t <- system.time(value <- f())[["elapsed"]]
		best <- min(best, t)
	}
	cat(sprintf("%-28s %8.3f\n", name, best))
	value
}

cat(sprintf("edgeR %s, R %s.%s, nthreads = %d\n", packageVersion("edgeR"), R.version$major, R.version$minor, nthreads))
y <- timeit("DGEList + normLibSizes", function() normLibSizes(DGEList(counts, group = group)))
y <- timeit("filterByExpr", function() y[filterByExpr(y, design), , keep.lib.sizes = FALSE])
cat("genes kept:", nrow(y), "\n")
y <- timeit("estimateDisp", function() estimateDisp(y, design))
fit <- timeit("glmQLFit", function() glmQLFit(y, design, nthreads = nthreads))
qlf <- timeit("glmQLFTest", function() glmQLFTest(fit, coef = ncol(design)))
fitl <- timeit("glmQLFit(legacy)", function() glmQLFit(y, design, legacy = TRUE, nthreads = nthreads))
fit2 <- timeit("glmFit", function() glmFit(y, design, nthreads = nthreads))
lrt <- timeit("glmLRT", function() glmLRT(fit2, coef = ncol(design)))
tt <- timeit("topTags", function() topTags(qlf, n = Inf))
yc <- timeit("estimateDisp (classic)", function() estimateDisp(y))
et <- timeit("exactTest", function() exactTest(yc))
cat("DE (QL, FDR 0.05):", sum(p.adjust(qlf$table$PValue, "BH") < 0.05), "\n")
