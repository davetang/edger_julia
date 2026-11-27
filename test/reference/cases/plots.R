# Phase 6e: the numbers behind the plots (plotMDS, plotMD, plotBCV,
# plotQLDisp, plotSmear and maPlot, plotSpliceDGE, limma's plotSplice).
# Most plot functions return nothing, so they are run with their drawing
# functions (plot, points, ...) replaced by ones that record their
# arguments.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# Run f(...) with the drawing functions it calls recording their arguments;
# returns f's value and the recorded calls
captured <- function(f, ...) {
	calls <- list()
	env <- new.env(parent = environment(f))
	for(nm in c("plotWithHighlights", "plot", "points", "lines", "abline", "legend", "axis", "mtext", "grid"))
		assign(nm, local({
			fn <- nm
			function(...) {
				calls[[length(calls) + 1L]] <<- c(list(fn = fn), list(...))
				invisible()
			}
		}), envir = env)
	environment(f) <- env
	value <- f(...)
	list(value = value, calls = calls)
}
first_call <- function(cap, fn) cap$calls[[which(vapply(cap$calls, `[[`, "", "fn") == fn)[1]]]

d <- ql_data()
y <- normLibSizes(DGEList(d$counts, group = d$group))
write_ref("norm_factors", y$samples$norm.factors)

# --- plotMDS
put_mds <- function(name, m) {
	write_ref(paste0(name, "_values"), m$eigen.values)
	write_ref(paste0(name, "_vectors"), unname(m$eigen.vectors))
	write_ref(paste0(name, "_var"), m$var.explained)
	write_ref(paste0(name, "_dd"), unname(m$distance.matrix.squared))
	write_ref(paste0(name, "_x"), m$x)
	write_ref(paste0(name, "_y"), m$y)
	write_ref(paste0(name, "_top"), m$top)
	write_ref(paste0(name, "_axislabel"), m$axislabel)
}
put_mds("mds", plotMDS(y, plot = FALSE))
put_mds("mds_common", plotMDS(y, gene.selection = "common", top = 100, plot = FALSE))
put_mds("mds_dim", plotMDS(y, dim.plot = c(3, 2), top = 50, prior.count = 5, plot = FALSE))
lc <- cpm(y, log = TRUE)
lc[3, 2] <- NA
lc[7, 5] <- Inf
put_mds("mds_matrix", plotMDS(lc, top = 1000, plot = FALSE))
put_mds("mds_matrix_common", plotMDS(lc, top = 1000, gene.selection = "common", plot = FALSE))

# --- plotMD
put_md <- function(name, cap) {
	a <- first_call(cap, "plotWithHighlights")
	write_ref(paste0(name, "_x"), a$x)
	write_ref(paste0(name, "_y"), a$y)
	write_ref(paste0(name, "_main"), as.character(a$main))
	if(!is.null(a$status)) write_ref(paste0(name, "_status"), as.vector(a$status))
}
put_md("md_list", captured(edgeR:::plotMD.DGEList, y, column = 2))
put_md("md_list_name", captured(edgeR:::plotMD.DGEList, y, column = "Sample7", prior.count = 1))
w <- matrix(1, nrow(y), ncol(y))
w[c(5, 9, 40), 3] <- 0
w[11, 3] <- NA
yw <- y
yw$weights <- w
put_md("md_list_w", captured(edgeR:::plotMD.DGEList, yw, column = 3))
design <- model.matrix(~group, data = y$samples)
# glmFit accepts only positive weights: put zero and NA ones on the fit
fit <- glmFit(y, design, dispersion = 0.1)
fit$weights <- w
put_md("md_glm", captured(edgeR:::plotMD.DGEGLM, fit))
put_md("md_glm_coef", captured(edgeR:::plotMD.DGEGLM, fit, coef = 2, zero.weights = TRUE))
fit <- glmFit(y, design, dispersion = 0.1)
put_md("md_lrt", captured(edgeR:::plotMD.DGELRT, glmLRT(fit, coef = 2)))
put_md("md_lrt_f", captured(edgeR:::plotMD.DGELRT, glmLRT(fit, coef = 2:3), contrast = 2, p.value = 0.01))
s <- sim_data()
ys <- estimateDisp(normLibSizes(DGEList(s$counts, group = s$group)))
write_ref("sim_norm_factors", ys$samples$norm.factors)
write_ref("sim_common", ys$common.dispersion)
write_ref("sim_trended", ys$trended.dispersion)
write_ref("sim_tagwise", ys$tagwise.dispersion)
write_ref("sim_AveLogCPM", ys$AveLogCPM)
et <- exactTest(ys)
put_md("md_exact", captured(edgeR:::plotMD.DGEExact, et))

# --- plotBCV: the average log-CPM it computes when AveLogCPM is absent
ya <- ys
ya$AveLogCPM <- NULL
write_ref("bcv_A", first_call(captured(plotBCV, ya), "plot")[[2]])

# --- plotQLDisp
yq <- estimateDisp(y, design)
put_ql <- function(name, fit) {
	v <- captured(plotQLDisp, fit)$value
	write_ref(paste0(name, "_x"), v$x)
	write_ref(paste0(name, "_y"), v$y)
}
put_ql("qld", glmQLFit(yq, design))
put_ql("qld_legacy", glmQLFit(yq, design, legacy = TRUE))
fq <- glmQLFit(yq, design)
fq$AveLogCPM <- NULL
put_ql("qld_noave", fq)

# --- maPlot and plotSmear (their smearing uses runif(): record the draws)
put_ma <- function(name, m) {
	write_ref(paste0(name, "_A"), m$A)
	write_ref(paste0(name, "_M"), m$M)
	write_ref(paste0(name, "_w"), m$w)
	write_ref(paste0(name, "_v"), m$v)
}
lib <- ys$samples$lib.size * ys$samples$norm.factors
grp <- ys$samples$group
xa <- 1e6 * rowMeans(t(t(ys$counts[, grp == "A"]) / lib[grp == "A"]))
xb <- 1e6 * rowMeans(t(t(ys$counts[, grp == "B"]) / lib[grp == "B"]))
set.seed(11)
cap <- captured(maPlot, xa, xb, smearWidth = 0.5, lowess = TRUE, de.tags = 1:5)
set.seed(11)
write_ref("ma_u", runif(sum(cap$value$w)))
put_ma("ma", cap$value)
low <- first_call(cap, "lines")[[2]]
write_ref("ma_lowess_x", low$x)
write_ref("ma_lowess_y", low$y)
set.seed(12)
m <- maPlot(xa, xb, normalize = TRUE, plot.it = FALSE)
set.seed(12)
write_ref("ma_norm_u", runif(sum(m$w)))
put_ma("ma_norm", m)
la <- c(-30, -26, 2, 5, 8, 3, 1, 4, 6, 7)
lf <- c(-4, 6, 1, -2, 0.5, 25, -0.2, 0.3, 1.5, -1)
set.seed(13)
put_ma("ma_given", maPlot(NULL, NULL, logAbundance = la, logFC = lf, smearWidth = 2, plot.it = FALSE))
set.seed(13)
write_ref("ma_given_u", runif(2))
pdf(NULL)
set.seed(14)
sm <- plotSmear(ys, pair = c("B", "A"), de.tags = rownames(ys)[c(3, 1, 8)], smearWidth = 0.7)
set.seed(14)
write_ref("smear_u", runif(sum(sm$w)))
put_ma("smear", sm)
put_ma("smear_exact", plotSmear(et))
invisible(dev.off())

# --- plotSpliceDGE and plotSplice
sp <- splice_data()
ysp <- normLibSizes(DGEList(sp$counts, group = sp$group, genes = sp$genes))
dsp <- model.matrix(~group, data = ysp$samples)
ysp <- estimateDisp(ysp, dsp)
put_splice <- function(name, cap) {
	p <- first_call(cap, "plot")
	write_ref(paste0(name, "_y"), p[[2]])
	write_ref(paste0(name, "_main"), p$main)
	write_ref(paste0(name, "_xlab"), p$xlab)
	write_ref(paste0(name, "_ylab"), p$ylab)
	m <- vapply(cap$calls, `[[`, "", "fn") == "points"
	if(any(m)) {
		pt <- cap$calls[[which(m)]]
		write_ref(paste0(name, "_marked"), as.integer(pt[[2]]))
		write_ref(paste0(name, "_cex"), rep_len(pt$cex, length(pt[[2]])))
	}
	m <- vapply(cap$calls, `[[`, "", "fn") == "mtext"
	if(any(m)) write_ref(paste0(name, "_mtext"), cap$calls[[which(m)]][[2]])
}
ds <- diffSpliceDGE(glmFit(ysp, dsp), coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE)
put_splice("sdge_1", captured(plotSpliceDGE, ds))
put_splice("sdge_3", captured(plotSpliceDGE, ds, rank = 3L, FDR = 0.5))
write_ref("sdge_id_gene", ds$gene.genes$GeneID[7])
put_splice("sdge_id", captured(plotSpliceDGE, ds, geneid = ds$gene.genes$GeneID[7], FDR = 0.9))
ds0 <- diffSpliceDGE(glmFit(ysp, dsp), coef = 2, geneid = "GeneID", verbose = FALSE)
put_splice("sdge_noexon", captured(plotSpliceDGE, ds0, rank = 2L))
fq <- glmQLFit(ysp, dsp)
dn <- edgeR:::diffSplice.DGEGLM(fq, coef = 2, geneid = "GeneID", exonid = "ExonID", verbose = FALSE)
put_splice("splice_1", captured(limma::plotSplice, dn))
put_splice("splice_4", captured(limma::plotSplice, dn, rank = 4L, FDR = 0.5))
write_ref("splice_id_gene", dn$gene.genes$GeneID[10])
put_splice("splice_id", captured(limma::plotSplice, dn, geneid = dn$gene.genes$GeneID[10], FDR = 1, xlab = "Feature"))
