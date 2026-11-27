# Data sets shared by the reference cases. Each function sets its own seed,
# so every case that calls it gets identical data. Sourced by make_refs.R.
#
# SPDX-License-Identifier: GPL-2.0-or-later

sim_data <- function()
# Negative binomial counts: 200 genes x 6 libraries in two groups, 20 genes up
# 4-fold in group B, BCV 0.3 (dispersion 0.09). Awkward rows on purpose:
# genes 50-51 all zero, gene 52 absent from group B, gene 53 dominating
# every library.
{
	set.seed(20261127)
	ngenes <- 200L
	group <- factor(rep(c("A", "B"), each = 3L))
	lib_size <- round(runif(6L, 0.6e6, 1.4e6))
	abundance <- rgamma(ngenes, shape = 0.6, rate = 0.6) / ngenes
	fold <- rep(1, ngenes)
	fold[1:20] <- 4
	mu <- outer(abundance, lib_size) * cbind(1, 1, 1, fold, fold, fold)
	counts <- matrix(rnbinom(ngenes * 6L, mu = mu, size = 1 / 0.09), ngenes, 6L)
	counts[c(50L, 51L), ] <- 0L
	counts[52L, 4:6] <- 0L
	counts[53L, ] <- counts[53L, ] + 500000L
	storage.mode(counts) <- "integer"
	list(counts = counts, group = group)
}

sparse_data <- function()
# Low counts with many zeros and ties, as in single-cell or shallow data:
# 300 genes x 8 libraries in two groups of 4, library sizes varying 4-fold,
# 30 genes up 3-fold in "trt". Even-numbered genes are zero in library 1.
{
	set.seed(1103)
	ngenes <- 300L
	group <- factor(rep(c("ctl", "trt"), each = 4L))
	lib_scale <- c(0.5, 1, 1.5, 2, 0.6, 1.1, 1.4, 1.9)
	abundance <- rgamma(ngenes, shape = 0.4, rate = 0.2)
	mu <- outer(abundance, lib_scale)
	mu[1:30, 5:8] <- mu[1:30, 5:8] * 3
	counts <- matrix(rnbinom(ngenes * 8L, mu = mu, size = 2), ngenes, 8L)
	counts[, 1] <- pmin(counts[, 1], ifelse(seq_len(ngenes) %% 2L == 0L, 0L, counts[, 1]))
	storage.mode(counts) <- "integer"
	list(counts = counts, group = group)
}

ql_data <- function()
# For the quasi-likelihood tests: 600 genes x 9 libraries in three groups of
# 3, crossed with a batch effect. Genewise dispersions scatter around an
# abundance trend (scaled inverse chi-square on 8 df), 12 genes are outliers
# with dispersion 1, genes 1-20 are up 3-fold in group B and genes 21-40 down
# 4-fold in group C. Genes 100-101 are all zero and gene 102 is absent from
# group C. Genes are named g1, g2, ...
{
	set.seed(4417)
	ngenes <- 600L
	group <- factor(rep(c("A", "B", "C"), each = 3L))
	batch <- factor(rep(1:3, 3L))
	lib_size <- round(runif(9L, 0.5e6, 2e6))
	abundance <- rgamma(ngenes, shape = 0.5, rate = 0.5) / ngenes
	trend <- 0.02 + 0.2 / sqrt(abundance * 1e6 / 50 + 1)
	disp <- trend * 8 / rchisq(ngenes, df = 8)
	disp[sample(ngenes, 12L)] <- 1
	fold <- matrix(1, ngenes, 9L)
	fold[1:20, 4:6] <- 3
	fold[21:40, 7:9] <- 1 / 4
	batch_fx <- c(1, 1.3, 0.8)[as.integer(batch)]
	mu <- outer(abundance, lib_size) * fold * matrix(batch_fx, ngenes, 9L, byrow = TRUE)
	counts <- matrix(rnbinom(ngenes * 9L, mu = mu, size = 1 / disp), ngenes, 9L)
	counts[c(100L, 101L), ] <- 0L
	counts[102L, 7:9] <- 0L
	storage.mode(counts) <- "integer"
	rownames(counts) <- paste0("g", seq_len(ngenes))
	list(counts = counts, group = group, batch = batch)
}

splice_data <- function()
# Exon-level counts for the splicing tests: 120 genes with 1 to 14 exons,
# 9 libraries in three groups (crossed with a batch), the first exon of
# genes G001-G015 up 4-fold in group B. Rows are shuffled, so the code has to
# sort exons by gene. Annotation: GeneID, ExonID, a gene-level Symbol and an
# exon-level Length.
{
	set.seed(808)
	ngenes <- 120L
	nex <- sample(c(1L, 2L, 3L, 4L, 6L, 9L, 14L), ngenes, replace = TRUE, prob = c(0.1, 0.2, 0.2, 0.2, 0.15, 0.1, 0.05))
	ids <- sprintf("G%03d", seq_len(ngenes))
	geneid <- rep(ids, nex)
	exonid <- unlist(lapply(nex, seq_len))
	nexon <- length(geneid)
	group <- factor(rep(c("A", "B", "C"), each = 3L))
	batch <- factor(rep(1:3, 3L))
	ab <- rgamma(ngenes, 1, 0.01)[match(geneid, ids)] * rgamma(nexon, 4, 4)
	fold <- matrix(1, nexon, 9L)
	fold[geneid %in% ids[1:15] & exonid == 1L, 4:6] <- 4
	lib <- runif(9L, 0.8, 1.2)
	mu <- outer(ab, lib) * fold
	counts <- matrix(rnbinom(nexon * 9L, mu = mu, size = 10), nexon, 9L)
	storage.mode(counts) <- "integer"
	genes <- data.frame(GeneID = geneid, ExonID = exonid, Symbol = paste0("Sym", geneid),
		Length = round(runif(nexon, 50, 500)))
	o <- sample(nexon)
	list(counts = counts[o, ], group = group, batch = batch, genes = genes[o, ])
}
