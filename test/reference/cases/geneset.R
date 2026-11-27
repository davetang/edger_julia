# Phase 6c: gene set tests (camera, fry) and the negative binomial z-scores
# behind them.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# --- zscoreNBinom
q <- c(0, 0.3, 0, 1, 2.6, 5, 7.2, 12, 40, 400, 3, 0.8)
mu <- c(0.5, 2, 30, 1, 2, 9, 3, 12.5, 41, 120, 1e-3, 0.8)
size <- c(10, 0.5, 2, 1e3, 3.3, 1, 7, 50, 2, 0.8, 4, 2)
write_ref("zq", q)
write_ref("zmu", mu)
write_ref("zsize", size)
write_ref("znb", zscoreNBinom(q, size = size, mu = mu))

# --- Data and sets
d <- ql_data()
y <- normLibSizes(DGEList(d$counts, group = d$group))
write_ref("norm_factors", y$samples$norm.factors)
design <- model.matrix(~0 + d$group)
colnames(design) <- c("A", "B", "C")
y <- estimateDisp(y, design)
write_ref("common", y$common.dispersion)
write_ref("trended", y$trended.dispersion)
write_ref("tagwise", y$tagwise.dispersion)
write_ref("AveLogCPM", y$AveLogCPM)
set.seed(91)
sets <- list(upB = 1:20, downC = 21:40, random = sample(600, 30), ids = paste0("g", c(5, 17, 33, 98, 150, 151, 152)))
write_ref("set_random", sets$random)
write_ref("zdge", .zscoreDGE <- edgeR:::.zscoreDGE(y, design = design, contrast = c(-1, 1, 0)))

put_tab <- function(name, tab) {
	tab <- data.frame(rownames = rownames(tab), tab, stringsAsFactors = FALSE)
	rownames(tab) <- NULL
	write_ref(name, tab)
}
put_tab("camera", camera(y, sets, design, contrast = c(-1, 1, 0)))
put_tab("camera_C", camera(y, sets, design, contrast = "C"))
put_tab("camera_est", camera(y, sets, design, contrast = c(-1, 0, 1), inter.gene.cor = NA))
put_tab("camera_ranks", camera(y, sets, design, contrast = c(-1, 1, 0), use.ranks = TRUE))
put_tab("camera_one", camera(y, sets$upB, design, contrast = c(-1, 1, 0), sort = FALSE))
fit <- glmQLFit(y, design)
put_tab("camera_glm", camera(fit, sets, contrast = c(-1, 1, 0)))
fitl <- glmQLFit(y, design, legacy = TRUE)
put_tab("camera_glm_legacy", camera(fitl, sets, contrast = c(-1, 0, 1)))
set.seed(92)
z <- matrix(rnorm(600 * 9), 600, 9)
z[1:20, 4:6] <- z[1:20, 4:6] + 1
write_ref("zmat", z)
w <- c(1, 2, 1, 0.5, 1, 1.5, 1, 1, 2)
write_ref("aw", w)
put_tab("camera_default_w", camera(z, sets[1:3], design, contrast = c(-1, 1, 0), weights = w))
put_tab("camera_nondir", camera(z, sets[1:3], design, contrast = 2, directional = FALSE))
rs <- rankSumTestWithCorrelation(1:20, statistics = z[, 4], correlation = 0.1, df = 30)
write_ref("ranksum", unname(rs))

put_tab("fry", fry(y, sets, design, contrast = c(-1, 1, 0)))
put_tab("fry_glm", fry(fit, sets, contrast = c(-1, 0, 1)))
put_tab("fry_one", fry(y, sets$downC, design, contrast = "C"))
for(st in c("none", "residual.sd", "posterior.sd", "p2"))
	put_tab(paste0("fry_default_", gsub(".", "_", st, fixed = TRUE)), fry(z, sets[1:3], design, contrast = c(-1, 1, 0), standardize = st))
put_tab("fry_mixed", fry(z, sets[1:3], design, contrast = 2, sort = "mixed"))
