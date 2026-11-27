# Phase 2: glmLRT, topTags and decideTests.
#
# SPDX-License-Identifier: GPL-2.0-or-later

lrt_refs <- function(prefix, lrt) {
	tab <- lrt$table
	write_ref(paste0(prefix, "_table"), tab)
	write_ref(paste0(prefix, "_df_test"), lrt$df.test)
	write_ref(paste0(prefix, "_comparison"), as.character(lrt$comparison))
}

d <- sim_data()
counts <- d$counts
nr <- nrow(counts)
write_ref("counts", counts)
write_ref("group", d$group)

# Two groups through the DGEList path, with gene annotation
y <- normLibSizes(DGEList(counts, group = d$group, genes = data.frame(Symbol = paste0("G", seq_len(nr)))))
y$common.dispersion <- 0.09
write_ref("norm_factors", y$samples$norm.factors)
fit <- glmFit(y)
lrt <- glmLRT(fit)
lrt_refs("two", lrt)
write_ref("top_default", topTags(lrt)$table)
write_ref("top_all", topTags(lrt, n = Inf)$table)
write_ref("top_logFC", topTags(lrt, n = 25, sort.by = "logFC")$table)
write_ref("top_none_holm", topTags(lrt, n = 25, sort.by = "none", adjust.method = "holm")$table)
write_ref("top_sig", topTags(lrt, n = Inf, p.value = 0.05)$table)
for(m in c("BY", "bonferroni", "hommel", "hochberg", "none"))
	write_ref(paste0("top_", m), topTags(lrt, n = 15, adjust.method = m)$table)
write_ref("dt_default", as.vector(decideTests(lrt)))
write_ref("dt_lfc", as.vector(decideTests(lrt, lfc = 1)))
write_ref("dt_holm", as.vector(decideTests(lrt, adjust.method = "holm", p.value = 0.1)))
write_ref("coef1", glmLRT(fit, coef = 1)$table)

# Three groups: several coefficients, names, contrasts
s <- sparse_data()
group3 <- factor(c("a", "a", "a", "b", "b", "c", "c", "c"))
design3 <- model.matrix(~group3)
write_ref("sparse_counts", s$counts)
write_ref("design3", unname(design3))
write_ref("design3_names", colnames(design3))
fit3 <- glmFit(s$counts, design3, dispersion = 0.2)
lrt_refs("multi", glmLRT(fit3, coef = 2:3))
lrt_refs("named", glmLRT(fit3, coef = "group3c"))
lrt_refs("contrast", glmLRT(fit3, contrast = c(0, -1, 1)))
lrt_refs("contrast_half", glmLRT(fit3, contrast = c(0, 0.5, -1)))
lrt_refs("contrast2", glmLRT(fit3, contrast = cbind(c(0, 1, 0), c(0, -1, 1))))
lrt_multi <- glmLRT(fit3, coef = 2:3)
write_ref("multi_top", topTags(lrt_multi, n = 20)$table)
write_ref("multi_dt", as.vector(decideTests(lrt_multi)))
write_ref("multi_dt_lfc", as.vector(decideTests(lrt_multi, lfc = 1)))

# A general design with a covariate (Levenberg) and a contrast
cov <- c(1.2, 0.3, -0.5, 0.8, -1.1, 0.4)
design <- unname(cbind(1, as.integer(d$group == "B"), cov))
write_ref("design", design)
fitc <- glmFit(counts, design, dispersion = 0.09)
lrt_refs("cov", glmLRT(fitc))
lrt_refs("cov_contrast", glmLRT(fitc, contrast = c(0, 1, -1)))
