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

# --- roast and mroast. Their rotations use rnorm(): each call is run after
# set.seed(), and the same stream of standard normals is written for the
# Julia tests to replay (nrot * (df.residual + 1) per gene set). nrot = 1100
# and 1500 take two chunks of rotations.
rotated <- function(name, seed, nnormals, f) {
	set.seed(seed)
	value <- f()
	set.seed(seed)
	write_ref(paste0(name, "_normals"), rnorm(nnormals))
	value
}
put_roast <- function(name, r) {
	write_ref(paste0(name, "_p"), r$p.value$P.Value)
	write_ref(paste0(name, "_active"), r$p.value$Active.Prop)
	write_ref(paste0(name, "_ngenes"), r$ngenes.in.set)
}
neff <- ncol(d$counts) - ncol(design) + 1
put_roast("roast", rotated("roast", 31, 1100 * neff,
	function() roast(y, sets$upB, design, contrast = c(-1, 1, 0), nrot = 1100)))
put_tab("mroast", rotated("mroast", 32, 4 * 199 * neff,
	function() mroast(y, sets, design, contrast = c(-1, 1, 0), nrot = 199)))
put_tab("mroast_glm", rotated("mroast_glm", 33, 2 * 99 * neff,
	function() mroast(fitl, sets[1:2], contrast = c(-1, 0, 1), nrot = 99, sort = "mixed")))
gw <- c(rep(1, 10), rep(-1, 5), seq(0.5, 2.5, length.out = 5))
write_ref("gene_weights", gw)
put_roast("roast_floor", rotated("roast_floor", 34, 199 * neff,
	function() roast(z, sets$upB, design, contrast = 2, set.statistic = "floormean", nrot = 199)))
put_roast("roast_mean50", rotated("roast_mean50", 35, 199 * neff,
	function() roast(z, 1:20, design, contrast = c(-1, 1, 0), set.statistic = "mean50", gene.weights = gw, nrot = 199)))
put_roast("roast_msq", rotated("roast_msq", 36, 1500 * neff,
	function() roast(z, 1:20, design, contrast = c(-1, 1, 0), set.statistic = "msq", gene.weights = gw, nrot = 1500)))
gw600 <- rep(1, 600)
gw600[1:40] <- seq(-1, 2, length.out = 40)
write_ref("gene_weights_600", gw600)
put_tab("mroast_trend", rotated("mroast_trend", 37, 3 * 199 * neff,
	function() mroast(z, sets[1:3], design, contrast = 2, trend = TRUE, gene.weights = gw600, nrot = 199,
		sort = "mixed", midp = FALSE)))
put_tab("mroast_robust", rotated("mroast_robust", 38, 3 * 99 * neff,
	function() mroast(z, sets[1:3], design, contrast = 3, robust = TRUE, nrot = 99, sort = "none")))

# --- romer (rnorm(df.residual + 1) per rotation) and propTrueNull
put_romer <- function(name, r) {
	r <- data.frame(rownames = rownames(r), r, stringsAsFactors = FALSE)
	rownames(r) <- NULL
	write_ref(name, r)
}
nrom <- ncol(d$counts) - ncol(design) + 1
put_romer("romer", rotated("romer", 41, 199 * nrom,
	function() romer(y, sets[1:3], design, contrast = c(-1, 1, 0), nrot = 199)))
put_romer("romer_glm", rotated("romer_glm", 42, 99 * nrom,
	function() romer(fitl, sets[1:3], contrast = c(-1, 0, 1), nrot = 99)))
put_romer("romer_floor", rotated("romer_floor", 43, 199 * nrom,
	function() romer(z, sets[1:3], design, contrast = 2, set.statistic = "floormean", nrot = 199)))
put_romer("romer_mean50", rotated("romer_mean50", 44, 199 * nrom,
	function() romer(z, sets[1:3], design, contrast = c(-1, 1, 0), set.statistic = "mean50", nrot = 199)))
put_romer("romer_noshrink", rotated("romer_noshrink", 45, 99 * nrom,
	function() romer(z, sets[1:3], design, contrast = 3, shrink.resid = FALSE, array.weights = w, nrot = 99)))
put_romer("romer_one", rotated("romer_one", 46, 99 * nrom,
	function() romer(z, 1:20, design, contrast = 2, nrot = 99)))
rr <- rotated("romer_top", 47, 99 * nrom, function() romer(z, sets[1:3], design, contrast = 2, nrot = 99))
put_romer("romer_top_down", topRomer(rr, n = 2, alternative = "down"))
put_romer("romer_top_mixed", topRomer(rr, alternative = "mixed"))
pz <- 2 * pnorm(-abs(z[, 4]))
for(m in c("lfdr", "mean", "hist")) write_ref(paste0("ptn_", m), propTrueNull(pz, method = m))
