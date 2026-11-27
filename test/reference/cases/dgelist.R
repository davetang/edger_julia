# Phase 1: DGEList construction, subsetting, offsets and library sizes.
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- sim_data()
write_ref("counts", d$counts)
write_ref("group", d$group)

y <- DGEList(d$counts, group = d$group)
write_ref("samples", y$samples)
write_ref("group_levels", levels(y$samples$group))

# No group: every sample in group "1"
write_ref("nogroup_samples", DGEList(d$counts)$samples)

# User library sizes, norm factors and level order
lib <- c(1.1e6, 0.9e6, 1.0e6, 1.2e6, 0.8e6, 1.05e6)
nf <- c(1.1, 0.9, 1.05, 0.95, 1, 1)
nf <- nf / exp(mean(log(nf)))
yc <- DGEList(d$counts, group = factor(d$group, levels = c("B", "A")), lib.size = lib, norm.factors = nf)
write_ref("custom_lib_size", lib)
write_ref("custom_norm_factors", nf)
write_ref("custom_samples", yc$samples)
write_ref("custom_group_levels", levels(yc$samples$group))
write_ref("custom_offset", getOffset(yc))
write_ref("custom_norm_lib_sizes", getNormLibSizes(yc))
write_ref("custom_norm_lib_sizes_log", getNormLibSizes(yc, log = TRUE))
write_ref("matrix_norm_lib_sizes", getNormLibSizes(d$counts))

# remove.zeros drops genes 50 and 51 (library sizes are kept)
y0 <- suppressMessages(DGEList(d$counts, group = d$group, remove.zeros = TRUE))
write_ref("remove_zeros_rownames", rownames(y0))
write_ref("remove_zeros_lib_size", y0$samples$lib.size)

# Subsetting
keep <- rowSums(d$counts >= 50) >= 3
write_ref("keep", keep)
write_ref("subset_kept_lib_size", y[keep, ]$samples$lib.size)
write_ref("subset_new_lib_size", y[keep, , keep.lib.sizes = FALSE]$samples$lib.size)
write_ref("subset_cols_levels", levels(y[, 1:3]$samples$group))
write_ref("subset_by_name", y[c("5", "10"), c("Sample2", "Sample4")]$counts)
