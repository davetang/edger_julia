# kegga and topKEGG on gene-to-pathway tables given by the user (no
# download), from edgeR test results and from gene lists; R's phyper and
# dhyper. (goana needs Bioconductor's GO.db and org.*.eg.db, which are not
# in the reference environment; it shares kegga's test.)
#
# SPDX-License-Identifier: GPL-2.0-or-later

# --- phyper and dhyper
hq <- c(0, 1, 2, 3, 5, 7, 2, 10, 0, 30, 15, 4.5, 60)
hm <- c(10, 10, 10, 10, 10, 30, 3, 50, 1, 200, 40, 12, 80)
hn <- c(20, 20, 20, 20, 20, 5, 100, 500, 1000, 300, 60, 30, 20)
hk <- c(8, 8, 8, 8, 8, 20, 10, 100, 5, 120, 50, 15, 90)
write_ref("hq", hq); write_ref("hm", hm); write_ref("hn", hn); write_ref("hk", hk)
for(lt in c(TRUE, FALSE)) for(lg in c(TRUE, FALSE))
	write_ref(sprintf("phyper_%s_%s", lt, lg), phyper(hq, hm, hn, hk, lower.tail = lt, log.p = lg))
write_ref("dhyper", dhyper(floor(hq), hm, hn, hk))
write_ref("dhyper_log", dhyper(floor(hq), hm, hn, hk, log = TRUE))

# --- The data of the gene set tests (geneset.R), and an LRT
d <- ql_data()
y <- normLibSizes(DGEList(d$counts, group = d$group))
design <- model.matrix(~0 + d$group)
colnames(design) <- c("A", "B", "C")
y <- estimateDisp(y, design)
fit <- glmFit(y, design)
lrt <- glmLRT(fit, contrast = c(-1, 1, 0))
genes <- rownames(y)

# 25 pathways: P01 and P02 hold the genes up in B, the rest are random;
# some repeated rows, a missing value and a gene outside the universe
set.seed(61)
sizes <- c(25, 20, sample(8:80, 23, replace = TRUE))
gp <- do.call(rbind, lapply(seq_along(sizes), function(i) {
	g <- if(i == 1) c(genes[1:15], sample(genes, 10)) else if(i == 2) c(genes[5:20], sample(genes, 4)) else sample(genes, sizes[i])
	data.frame(GeneID = unique(g), PathwayID = sprintf("path:hsa%05d", 1000 + i))
}))
gp <- rbind(gp, gp[c(3, 50, 51), ], data.frame(GeneID = c(NA, "gX"), PathwayID = c("path:hsa01003", "path:hsa01004")))
rownames(gp) <- NULL
write_ref("gene_pathway", gp)
pn <- data.frame(PathwayID = sprintf("path:hsa%05d", 1000 + 1:26), Description = paste("Pathway", 1:26))
write_ref("pathway_names", pn)

put_tab <- function(name, tab) {
	tab <- data.frame(rownames = rownames(tab), tab, stringsAsFactors = FALSE, check.names = FALSE)
	rownames(tab) <- NULL
	write_ref(name, tab)
}
k1 <- kegga(lrt, gene.pathway = gp, pathway.names = pn)
put_tab("kegga_lrt", k1)
put_tab("kegga_lrt_restrict", kegga(lrt, gene.pathway = gp, pathway.names = pn, restrict.universe = TRUE, FDR = 0.1))
put_tab("kegga_f", kegga(glmLRT(fit, contrast = cbind(c(-1, 1, 0), c(-1, 0, 1))), gene.pathway = gp, pathway.names = pn))
yc <- suppressMessages(estimateDisp(y))
put_tab("kegga_exact", kegga(exactTest(yc, pair = c("A", "C")), gene.pathway = gp, pathway.names = pn))
k2 <- kegga(list(First = genes[1:30], Second = genes[100:160]), universe = genes, gene.pathway = gp, pathway.names = pn)
put_tab("kegga_lists", k2)
put_tab("kegga_one", kegga(genes[1:40], gene.pathway = gp, pathway.names = pn))
put_tab("top_kegg", topKEGG(k1))
put_tab("top_kegg_up", topKEGG(k1, sort = "up", number = 5, truncate.path = 8))
put_tab("top_kegg_p", topKEGG(k2, p.value = 0.5))
write_ref("de_up", genes[p.adjust(lrt$table$PValue, "BH") < 0.05 & lrt$table$logFC > 0])

# --- Wallenius' noncentral hypergeometric distribution (BiasedUrn), and the
# trend correction: goanaTrend, tricubeMovingAverage, kegga with a covariate
wx <- c(3, 0, 8, 5, 12, 40, 2, 30, 1, 150, 20)
wm1 <- c(10, 10, 10, 10, 30, 200, 5, 60, 25, 400, 80)
wm2 <- c(20, 20, 20, 20, 500, 1000, 3000, 40, 975, 3600, 920)
wn <- c(8, 8, 8, 8, 60, 150, 40, 50, 30, 600, 70)
wo <- c(1, 2.5, 0.3, 2.5, 1.7, 0.6, 4, 1.2, 0.05, 1.05, 8)
write_ref("wx", wx); write_ref("wm1", wm1); write_ref("wm2", wm2); write_ref("wn", wn); write_ref("wo", wo)
# (BiasedUrn's functions take one set of parameters at a time)
write_ref("dwnc", mapply(BiasedUrn::dWNCHypergeo, wx, wm1, wm2, wn, wo))
write_ref("pwnc_upper", mapply(function(x, m1, m2, n, o)
	BiasedUrn::pWNCHypergeo(x, m1, m2, n, o, lower.tail = FALSE) + BiasedUrn::dWNCHypergeo(x, m1, m2, n, o),
	wx, wm1, wm2, wn, wo))
write_ref("tma", tricubeMovingAverage(c(0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 0, 1, 1, 1, 0), span = 0.4))
set.seed(62)
glen <- round(rgamma(length(genes), 2, 0.002))
write_ref("gene_length", glen)
isde <- p.adjust(lrt$table$PValue, "BH") < 0.05
write_ref("goana_trend", goanaTrend(isde, glen))
put_tab("kegga_trend", kegga(lrt, gene.pathway = gp, pathway.names = pn, trend = TRUE))
put_tab("kegga_length", kegga(lrt, gene.pathway = gp, pathway.names = pn, trend = glen))
np <- goanaTrend(genes %in% genes[1:30], glen)
put_tab("kegga_nullprob", kegga(list(First = genes[1:30]), universe = genes, gene.pathway = gp, pathway.names = pn,
	null.prob = np))
