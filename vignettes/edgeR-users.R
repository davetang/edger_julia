# The R side of the vignette (vignettes/edgeR-users.md): the same analysis
# with edgeR, to run next to the Julia code. Run from the repository root:
#
#   Rscript vignettes/edgeR-users.R
#
# SPDX-License-Identifier: GPL-2.0-or-later

suppressPackageStartupMessages(library(edgeR))
counts <- read.delim("vignettes/data/counts.tsv", row.names = 1)
samples <- read.delim("vignettes/data/samples.tsv")

y <- DGEList(counts, group = samples$group)
keep <- filterByExpr(y)
y <- y[keep, , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
sum(keep)

design <- model.matrix(~patient + group, data = samples)
mds <- plotMDS(y, plot = FALSE)
round(100 * mds$var.explained[1:2])

y <- estimateDisp(y, design)
y$common.dispersion
sqrt(y$common.dispersion)

fit <- glmQLFit(y, design)
qlf <- glmQLFTest(fit, coef = "groupTreated")
topTags(qlf)
summary(decideTests(qlf))

tr <- glmTreat(fit, coef = "groupTreated", lfc = log2(1.5))
topTags(tr, n = 5)
pat <- glmQLFTest(fit, contrast = c(0, -1, 1, 0))
sum(topTags(pat, n = Inf)$table$FDR < 0.05)

fit2 <- glmFit(y, design)
lrt <- glmLRT(fit2, coef = "groupTreated")
topTags(lrt, n = 3)

yc <- estimateDisp(y)
et <- exactTest(yc)
topTags(et, n = 3)

options(digits = 7)
topTags(qlf, n = 5)
