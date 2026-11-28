# offset.prior (new in edgeR 5.0): observation-specific normalization added
# to the log library sizes, through getOffset, cpm, rpkm, TMM in
# normLibSizes, renormalize.offset and sumTechReps. The all-zero genes of
# ql_data() are removed first: with them, edgeR's TMM misaligns the
# library-size matrix (PLAN.md, upstream issues).
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- ql_data()
counts <- d$counts[rowSums(d$counts) > 0, ]
write_ref("counts", unname(counts))
write_ref("rownames", rownames(counts))
write_ref("group", d$group)
# as catchSalmon builds it: log effective length factors, row means removed
set.seed(91)
LTxL <- log(matrix(rgamma(length(counts), shape = 8, rate = 8), nrow(counts)))
op <- LTxL - rowMeans(LTxL)
write_ref("offset_prior", op)

y <- DGEList(counts, group = d$group)
y$offset.prior <- op
y <- normLibSizes(y)
write_ref("nf_tmm", y$samples$norm.factors)
write_ref("nf_rle", suppressMessages(normLibSizes(y, method = "RLE"))$samples$norm.factors)
write_ref("getoffset", unname(getOffset(y)))
write_ref("cpm", unname(cpm(y)))
write_ref("logcpm", unname(cpm(y, log = TRUE)))
write_ref("cpm_matrix", unname(cpm(counts, lib.size = 1.1 * y$samples$lib.size, offset.prior = op, log = TRUE,
	prior.count = 1)))
set.seed(92)
gl <- round(runif(nrow(counts), 500, 5000))
write_ref("gene_length", gl)
write_ref("rpkm", unname(rpkm(y, gene.length = gl)))

design <- model.matrix(~group, data = y$samples)
y <- estimateDisp(y, design)
write_ref("common", y$common.dispersion)
write_ref("trended", y$trended.dispersion)
write_ref("tagwise", y$tagwise.dispersion)
write_ref("AveLogCPM", y$AveLogCPM)
tab <- function(x) { t <- x$table; rownames(t) <- NULL; t }
write_ref("ql", tab(glmQLFTest(glmQLFit(y, design), coef = 2)))
write_ref("lrt", tab(glmLRT(glmFit(y, design), coef = 3)))

# An offset matrix turned into a prior offset with normalized library sizes
y2 <- DGEList(counts, group = d$group)
y2$offset <- op + matrix(log(y2$samples$lib.size), nrow(counts), ncol(counts), byrow = TRUE)
y2 <- suppressMessages(normLibSizes(y2, renormalize.offset = TRUE))
write_ref("renorm_nf", y2$samples$norm.factors)
write_ref("renorm_offset_prior", unname(y2$offset.prior))

# Technical replicates: prior offsets are averaged
st <- sumTechReps(y, ID = c("a", "a", "b", "c", "c", "c", "d", "e", "e"))
write_ref("st_offset_prior", unname(st$offset.prior))
write_ref("st_nf", st$samples$norm.factors)
