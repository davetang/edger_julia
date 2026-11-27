# Phase 1: cpm, rpkm, addPriorCount, aveLogCPM and mglmOneGroup.
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- sim_data()
counts <- d$counts
nr <- nrow(counts)
nc <- ncol(counts)
write_ref("counts", counts)
write_ref("group", d$group)

# Inputs shared with the Julia tests
lib <- c(1.1e6, 0.9e6, 1.0e6, 1.2e6, 0.8e6, 1.05e6)
nf <- c(1.1, 0.9, 1.05, 0.95, 1, 1)
nf <- nf / exp(mean(log(nf)))
set.seed(7)
offset_mat <- matrix(log(lib), nr, nc, byrow = TRUE) + matrix(rnorm(nr * nc, sd = 0.1), nr, nc)
prior_vec <- seq(0.5, 3, length.out = nr)
gene_length <- round(runif(nr, 500, 5000))
disp_vec <- seq(0.01, 0.5, length.out = nr)
disp_vec[c(3, 40)] <- NA
weights_mat <- matrix(runif(nr * nc, 0.5, 2), nr, nc)
write_ref("lib", lib)
write_ref("nf", nf)
write_ref("offset_mat", offset_mat)
write_ref("prior_vec", prior_vec)
write_ref("gene_length", gene_length)
write_ref("disp_vec", disp_vec)
write_ref("weights_mat", weights_mat)

# cpm
write_ref("cpm_raw", cpm(counts))
write_ref("cpm_log", cpm(counts, log = TRUE))
write_ref("cpm_log_prior_half", cpm(counts, log = TRUE, prior.count = 0.5))
write_ref("cpm_log_prior_zero", cpm(counts, log = TRUE, prior.count = 0))  # NaN for zero counts
write_ref("cpm_log_prior_vec", cpm(counts, log = TRUE, prior.count = prior_vec))
write_ref("cpm_lib", cpm(counts, lib.size = lib))
write_ref("cpm_log_lib", cpm(counts, lib.size = lib, log = TRUE))
write_ref("cpm_offset_vec", cpm(counts, offset = log(lib)))
write_ref("cpm_log_offset_mat", cpm(counts, offset = offset_mat, log = TRUE))

y <- DGEList(counts, group = d$group, norm.factors = nf)
write_ref("cpm_dge", cpm(y))
write_ref("cpm_dge_log", cpm(y, log = TRUE))
write_ref("cpm_dge_unnormalized", cpm(y, normalized.lib.sizes = FALSE))
yo <- y
yo$offset <- offset_mat
write_ref("cpm_dge_offset_log", cpm(yo, log = TRUE))

# rpkm
write_ref("rpkm", rpkm(counts, gene.length = gene_length))
write_ref("rpkm_log", rpkm(counts, gene.length = gene_length, log = TRUE))
yg <- DGEList(counts, group = d$group, norm.factors = nf, genes = data.frame(GeneLength = gene_length))
write_ref("rpkm_dge_log", rpkm(yg, log = TRUE))

# addPriorCount: per-sample offsets and a scalar prior give one offset per
# sample; anything else gives a matrix
apc <- addPriorCount(counts, prior.count = 2)
write_ref("apc_y", apc$y)
write_ref("apc_offset", as.matrix(apc$offset)[1, ])
apc <- addPriorCount(counts, offset = offset_mat, prior.count = 1)
write_ref("apc_mat_y", apc$y)
write_ref("apc_mat_offset", as.matrix(apc$offset))
apc <- addPriorCount(counts, lib.size = lib, prior.count = prior_vec)
write_ref("apc_vec_y", apc$y)
write_ref("apc_vec_offset", as.matrix(apc$offset))

# aveLogCPM
write_ref("alc", aveLogCPM(counts))
write_ref("alc_dge", aveLogCPM(y))
write_ref("alc_disp_vec", aveLogCPM(counts, dispersion = disp_vec))  # NAs take the mean
write_ref("alc_weights", aveLogCPM(counts, weights = weights_mat, dispersion = 0.2))
write_ref("alc_offset_mat", aveLogCPM(counts, offset = offset_mat, prior.count = 0.5))
write_ref("alc_prior_zero", aveLogCPM(counts, prior.count = 0))      # all-zero genes: -1e8
write_ref("alc_poisson", aveLogCPM(counts, dispersion = 0))
write_ref("alc_all_zero", aveLogCPM(matrix(0, 3, 4)))

# mglmOneGroup
off <- log(colSums(counts))
write_ref("mog", mglmOneGroup(counts, dispersion = 0.1, offset = off))
write_ref("mog_poisson", mglmOneGroup(counts, offset = off))
write_ref("mog_matrix_args", mglmOneGroup(counts, dispersion = seq(0.01, 0.5, length.out = nr),
	offset = offset_mat, weights = weights_mat))
write_ref("mog_start", mglmOneGroup(counts, dispersion = 0.1, offset = off, coef.start = -8))
# From that poor start some genes fail to converge, and edgeR then returns an
# uninitialized value (in practice the previous gene's coefficient). Record
# which genes, via the C entry point mglmOneGroup calls.
fit <- .Call(edgeR:::.cxx_fit_one_group, counts, edgeR:::.compressOffsets(counts, offset = off),
	edgeR:::.compressDispersions(counts, 0.1), edgeR:::.compressWeights(counts, NULL),
	50, 1e-10, rep(-8, nr), 1L)
write_ref("mog_start_converged", fit$convergence)
