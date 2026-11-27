# Phase 6b: differential splicing (diffSpliceDGE, diffSplice, topSpliceDGE,
# topSplice).
#
# SPDX-License-Identifier: GPL-2.0-or-later

s <- splice_data()
group <- s$group
batch <- s$batch
write_ref("counts", unname(s$counts))
write_ref("group", group)
write_ref("batch", batch)
genes <- s$genes
rownames(genes) <- NULL
write_ref("genes", genes)
y <- normLibSizes(DGEList(s$counts, group = group, genes = s$genes))
write_ref("norm_factors", y$samples$norm.factors)
design <- model.matrix(~group)
y <- estimateDisp(y, design)
write_ref("tagwise", y$tagwise.dispersion)
write_ref("trended", y$trended.dispersion)
write_ref("common", y$common.dispersion)
write_ref("AveLogCPM", y$AveLogCPM)

put_dsdge <- function(name, ds) {
	write_ref(paste0(name, "_coefficients"), ds$coefficients)
	write_ref(paste0(name, "_exon_p"), ds$exon.p.value)
	write_ref(paste0(name, "_gene_p"), as.vector(ds$gene.p.value))
	write_ref(paste0(name, "_simes"), ds$gene.Simes.p.value)
	if(is.null(ds$exon.F)) {
		write_ref(paste0(name, "_exon_stat"), ds$exon.LR)
		write_ref(paste0(name, "_gene_stat"), as.vector(ds$gene.LR))
	} else {
		write_ref(paste0(name, "_exon_stat"), ds$exon.F)
		write_ref(paste0(name, "_gene_stat"), as.vector(ds$gene.F))
		write_ref(paste0(name, "_gene_df_prior"), ds$gene.df.prior)
	}
	g <- ds$genes
	rownames(g) <- NULL
	write_ref(paste0(name, "_genes"), g)
	gg <- ds$gene.genes
	rownames(gg) <- NULL
	write_ref(paste0(name, "_gene_genes"), gg)
	write_ref(paste0(name, "_comparison"), as.character(ds$comparison))
}
fit <- glmFit(y, design)
ds <- diffSpliceDGE(fit, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE)
put_dsdge("lrt", ds)
for(test in c("Simes", "gene", "exon")) {
	tt <- topSpliceDGE(ds, test = test, number = 15)
	rownames(tt) <- NULL
	write_ref(paste0("lrt_top_", test), tt)
}
fitq <- glmQLFit(y, design)
dsq <- diffSpliceDGE(fitq, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE)
put_dsdge("ql", dsq)
tt <- topSpliceDGE(dsq, test = "gene", number = 15)
rownames(tt) <- NULL
write_ref("ql_top_gene", tt)
put_dsdge("ql_contrast", diffSpliceDGE(fitq, contrast = c(0, -1, 1), geneid = "GeneID", verbose = FALSE))
fitl <- glmQLFit(y, design, legacy = TRUE)
put_dsdge("legacy", diffSpliceDGE(fitl, coef = 3, geneid = "GeneID", exonid = "ExonID", verbose = FALSE))
put_dsdge("vector_ids", diffSpliceDGE(fit, coef = 2, geneid = s$genes$GeneID, verbose = FALSE))

put_ds <- function(name, d) {
	write_ref(paste0(name, "_coefficients"), as.vector(d$coefficients))
	write_ref(paste0(name, "_t"), as.vector(d$t))
	write_ref(paste0(name, "_p"), as.vector(d$p.value))
	write_ref(paste0(name, "_gene_F"), as.vector(d$gene.F))
	write_ref(paste0(name, "_gene_F_p"), as.vector(d$gene.F.p.value))
	write_ref(paste0(name, "_simes"), as.vector(d$gene.simes.p.value))
	write_ref(paste0(name, "_bonferroni"), as.vector(d$gene.bonferroni.p.value))
	write_ref(paste0(name, "_gene_df_prior"), d$gene.df.prior)
	write_ref(paste0(name, "_gene_s2_post"), d$gene.s2.post)
	write_ref(paste0(name, "_comparison"), as.character(d$comparison))
}
dsn <- edgeR:::diffSplice.DGEGLM(fitq, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE)
put_ds("new", dsn)
for(test in c("F", "simes", "t")) {
	tt <- limma::topSplice(dsn, test = test, number = 15)
	rownames(tt) <- NULL
	write_ref(paste0("new_top_", test), tt)
}
tt <- limma::topSplice(dsn, test = "F", number = 15, sort.by = "NExons")
rownames(tt) <- NULL
write_ref("new_top_nexons", tt)
put_ds("new_approx", edgeR:::diffSplice.DGEGLM(fitq, coef = 3, geneid = "GeneID", exonid = "ExonID", nexons.approx = 3L, verbose = FALSE))
put_ds("new_contrast", edgeR:::diffSplice.DGEGLM(fitq, contrast = c(0, -1, 1), geneid = "GeneID", exonid = "ExonID", verbose = FALSE))
put_ds("new_legacy", edgeR:::diffSplice.DGEGLM(fitl, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE))
designB <- model.matrix(~group + batch)
write_ref("designB", unname(designB))
fitB <- glmQLFit(y, designB)
put_ds("new_batch", edgeR:::diffSplice.DGEGLM(fitB, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE))
