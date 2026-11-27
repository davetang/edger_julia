#!/usr/bin/env Rscript
# The R half of compare/run.sh: run the standard edgeR workflows on a count
# table and write every result to a directory for compare/compare.jl.
#
#   Rscript compare/edger.R counts.tsv samples.tsv outdir
#
# counts.tsv: tab-separated, a header line, the gene IDs in the first column
# and one column of counts per library. samples.tsv: one row per library in
# the same order, the library names in the first column, a `group` column,
# and optionally other columns (blocking factors such as batch or patient),
# which enter the design before group: ~ <others> + group. The test is for
# the last coefficient (the last group level against the first); the exact
# test compares the first two group levels.
#
# SPDX-License-Identifier: GPL-2.0-or-later

suppressPackageStartupMessages(library(edgeR))
args <- commandArgs(trailingOnly = TRUE)
if(length(args) != 3L) stop("usage: Rscript compare/edger.R counts.tsv samples.tsv outdir")
out <- args[3]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
w <- function(name, df) write.table(df, file.path(out, paste0(name, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)

x <- read.delim(args[1], check.names = FALSE, stringsAsFactors = FALSE)
counts <- as.matrix(x[, -1])
rownames(counts) <- x[[1]]
samples <- read.delim(args[2], check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character")
if(nrow(samples) != ncol(counts)) stop("samples.tsv needs one row per column of counts")
if(is.null(samples$group)) stop("samples.tsv needs a group column")
blocks <- setdiff(names(samples)[-1], "group")
for(b in c(blocks, "group")) samples[[b]] <- factor(samples[[b]])
design <- model.matrix(reformulate(c(sprintf("`%s`", blocks), "group")), data = samples)
w("info", data.frame(key = c("edgeR", "R", "design"),
	value = c(format(packageVersion("edgeR")), paste(R.version$major, R.version$minor, sep = "."),
	          paste(colnames(design), collapse = " "))))

y <- DGEList(counts, group = samples$group)
keep <- filterByExpr(y, design)
y <- normLibSizes(y[keep, , keep.lib.sizes = FALSE])
w("keep", data.frame(keep = which(keep)))
w("norm", data.frame(norm_factors = y$samples$norm.factors))
y <- estimateDisp(y, design)
yr <- estimateDisp(y, design, robust = TRUE)
w("disp", data.frame(common = y$common.dispersion, trended = y$trended.dispersion,
	tagwise = y$tagwise.dispersion, tagwise_robust = yr$tagwise.dispersion))

coef <- ncol(design)
tab <- function(name, res) w(name, res$table)
fit <- glmQLFit(y, design)
tab("ql", glmQLFTest(fit, coef = coef))
tab("ql_robust", glmQLFTest(glmQLFit(y, design, robust = TRUE), coef = coef))
tab("treat", glmTreat(fit, coef = coef, lfc = log2(1.5)))
tab("lrt", glmLRT(glmFit(y, design), coef = coef))
tab("lrt_robust", glmLRT(glmFit(yr, design), coef = coef))
yc <- suppressMessages(estimateDisp(y))
tab("exact", exactTest(yc))
