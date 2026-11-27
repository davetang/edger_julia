# Phase 1: filterByExpr.
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- sim_data()
s <- sparse_data()
write_ref("sim_counts", d$counts)
write_ref("sim_group", d$group)
write_ref("sparse_counts", s$counts)
write_ref("sparse_group", s$group)

y <- normLibSizes(DGEList(d$counts, group = d$group))
write_ref("sim_norm_factors", y$samples$norm.factors)
write_ref("dge", filterByExpr(y))
write_ref("group", filterByExpr(d$counts, group = d$group))
write_ref("nogroup", suppressMessages(filterByExpr(d$counts)))

# Designs: group plus a covariate, and a covariate alone (hat() adds an
# intercept, which changes the leverages here)
covariate <- c(1.2, 0.3, -0.5, 0.8, -1.1, 0.4)
design <- unname(model.matrix(~ d$group + covariate))
attr(design, "assign") <- attr(design, "contrasts") <- NULL
write_ref("design", design)
write_ref("design_hat", hat(design))
write_ref("design_keep", filterByExpr(d$counts, design = design))
write_ref("covariate", covariate)
write_ref("covariate_hat", hat(cbind(covariate)))
write_ref("covariate_keep", filterByExpr(d$counts, design = cbind(covariate)))

write_ref("min_sample_size", filterByExpr(d$counts, min.sample.size = 2.5, min.count = 5))
for(p in c("stringent", "moderate", "lenient"))
	write_ref(paste0("preset_", p), filterByExpr(d$counts, group = d$group, preset = p))

# Larger groups (4), exercising large.n and min.prop
write_ref("sparse_keep", filterByExpr(s$counts, group = s$group))
write_ref("sparse_lenient", filterByExpr(s$counts, group = s$group, preset = "lenient"))
write_ref("sparse_large_n", filterByExpr(s$counts, group = s$group, large.n = 2, min.prop = 0.5, min.count = 3))
write_ref("sparse_lib", filterByExpr(s$counts, group = s$group, lib.size = colSums(s$counts) * 1.5))
