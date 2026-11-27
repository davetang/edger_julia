#!/usr/bin/env Rscript
# The example data for the vignette (vignettes/edgeR-users.md): simulated
# RNA-seq counts for 5,000 genes in six libraries, a control and a treated
# sample from each of three patients. Genes 1-250 are up 2- to 4-fold with
# treatment and genes 251-500 down by the same; patients differ in
# expression; genewise dispersions scatter around an abundance trend.
# Writes counts.tsv (GeneID then one column per library) and samples.tsv.
#
#   Rscript vignettes/data/make_example.R
#
# SPDX-License-Identifier: GPL-2.0-or-later

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))

set.seed(20261128)
ngenes <- 5000L
samples <- data.frame(
	sample = c("P1_ctl", "P1_trt", "P2_ctl", "P2_trt", "P3_ctl", "P3_trt"),
	patient = rep(c("P1", "P2", "P3"), each = 2L),
	group = rep(c("Control", "Treated"), 3L))
lib_size <- round(runif(6L, 8e6, 1.6e7))
abundance <- rgamma(ngenes, shape = 0.4, rate = 1)
abundance <- abundance / sum(abundance)
trend <- 0.03 + 0.4 / sqrt(abundance * 1e7 / 50 + 1)
disp <- trend * 8 / rchisq(ngenes, df = 8)
fold <- rep(1, ngenes)
fold[1:250] <- 2^runif(250, 1, 2)
fold[251:500] <- 2^-runif(250, 1, 2)
patient_fx <- matrix(exp(rnorm(ngenes * 3L, sd = 0.2)), ngenes, 3L)
mu <- outer(abundance, lib_size) * patient_fx[, rep(1:3, each = 2L)]
treated <- samples$group == "Treated"
mu[, treated] <- mu[, treated] * fold
counts <- matrix(rnbinom(ngenes * 6L, mu = mu, size = 1 / disp), ngenes, 6L)
colnames(counts) <- samples$sample

out <- data.frame(GeneID = sprintf("Gene%04d", seq_len(ngenes)), counts, check.names = FALSE)
write.table(out, file.path(here, "counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(samples, file.path(here, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote", ngenes, "genes x", ncol(counts), "libraries\n")
