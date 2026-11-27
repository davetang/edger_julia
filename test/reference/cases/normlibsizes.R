# Phase 1: normalization factors (normLibSizes).
#
# SPDX-License-Identifier: GPL-2.0-or-later

for(ds in c("sim", "sparse")) {
	d <- if(ds == "sim") sim_data() else sparse_data()
	x <- d$counts
	ref <- function(name, value) write_ref(paste0(ds, "_", name), value)
	ref("counts", x)
	for(m in c("TMM", "TMMwsp", "RLE", "upperquartile", "none"))
		ref(m, suppressWarnings(normLibSizes(x, method = m)))
	ref("TMM_ref1", normLibSizes(x, refColumn = 1))
	ref("TMM_trim", normLibSizes(x, logratioTrim = 0.2, sumTrim = 0.1))
	ref("TMM_unweighted", normLibSizes(x, doWeighting = FALSE))
	ref("TMM_Acutoff", normLibSizes(x, Acutoff = -16))
	ref("TMMwsp_unweighted", normLibSizes(x, method = "TMMwsp", doWeighting = FALSE))
	ref("TMMwsp_ref2", normLibSizes(x, method = "TMMwsp", refColumn = 2))
	ref("uq_median", suppressWarnings(normLibSizes(x, method = "upperquartile", p = 0.5)))
	lib <- colSums(x) * rep_len(c(1.2, 0.8), ncol(x))
	ref("lib", lib)
	ref("TMM_lib", normLibSizes(x, lib.size = lib))
	ref("TMMwsp_lib", normLibSizes(x, method = "TMMwsp", lib.size = lib))
}

# DGEList method
d <- sim_data()
write_ref("dge_group", d$group)
write_ref("dge_norm_factors", normLibSizes(DGEList(d$counts, group = d$group))$samples$norm.factors)

# RLE fails (NA factors) when every gene has a zero
z <- rbind(c(0, 5, 3), c(4, 0, 7), c(2, 1, 0), c(0, 0, 6))
write_ref("rle_zeros_counts", z)
write_ref("rle_zeros", normLibSizes(z, method = "RLE"))

# Degenerate inputs fall back to "none"
write_ref("single_sample", normLibSizes(matrix(1:5, 5, 1)))
write_ref("all_zero", normLibSizes(matrix(0, 4, 3)))

# Upper quartiles all zero: TMM picks the reference by sqrt column sums
q0 <- matrix(0L, 100, 4)
q0[1:3, ] <- c(10L, 20L, 30L)
q0[4:100, 1] <- rep(1:5, length.out = 97)
write_ref("q0_counts", q0)
write_ref("q0_TMM", suppressWarnings(normLibSizes(q0)))

# The User's Guide sequence: filter, subset with new library sizes, then TMM
y <- DGEList(d$counts, group = d$group)
y <- y[filterByExpr(y), , keep.lib.sizes = FALSE]
y <- normLibSizes(y)
write_ref("workflow_samples", y$samples)
write_ref("workflow_logcpm", cpm(y, log = TRUE))
