# Phase 6a: goodTuring, sumTechReps, older GLM dispersion functions
# (estimateGLMTrendedDisp, Pearson and deviance common dispersions,
# estimateGLMRobustDisp) and R's Nelder-Mead optim.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# --- goodTuring
set.seed(71)
gt1 <- rnbinom(500, mu = 3, size = 0.5)
gt2 <- c(rep(0, 40), rep(1, 120), rep(2, 44), rep(3, 24), rep(4, 13), rep(5, 8), rep(7, 3), 12, 30, 1000)
write_ref("gt1", gt1)
write_ref("gt2", gt2)
put_gt <- function(name, g) {
	write_ref(paste0(name, "_P0"), g$P0)
	write_ref(paste0(name, "_proportion"), g$proportion)
	write_ref(paste0(name, "_count"), g$count)
	write_ref(paste0(name, "_n"), g$n)
	write_ref(paste0(name, "_n0"), g$n0)
}
put_gt("g1", goodTuring(gt1))
put_gt("g2", goodTuring(gt2))
put_gt("g2_conf", goodTuring(gt2, conf = 1))
d <- sim_data()
write_ref("gtp", goodTuringProportions(d$counts[, 1:3]))

# --- sumTechReps
counts <- d$counts
y <- normLibSizes(DGEList(counts, group = d$group))
write_ref("norm_factors", y$samples$norm.factors)
ID <- c("s1", "s2", "s1", "s3", "s3", "s3")
st <- sumTechReps(y, ID = ID)
write_ref("st_counts", unname(st$counts))
write_ref("st_lib", st$samples$lib.size)
write_ref("st_nf", st$samples$norm.factors)
write_ref("st_group", st$samples$group)
write_ref("st_names", colnames(st))
yo <- y
set.seed(72)
yo$offset <- matrix(log(y$samples$lib.size), nrow(y), 6, byrow = TRUE) + matrix(rnorm(nrow(y) * 6, sd = 0.1), nrow(y), 6)
write_ref("offset", yo$offset)
write_ref("st_offset", unname(sumTechReps(yo, ID = ID)$offset))
write_ref("st_matrix", unname(sumTechReps(counts, ID = ID)))

# --- Nelder-Mead
o <- optim(c(-1.2, 1), function(p) 100 * (p[2] - p[1]^2)^2 + (1 - p[1])^2)
write_ref("nm_rosen", c(o$par, o$value, o$counts[1], o$convergence))

# --- Pearson and deviance common dispersions
q <- ql_data()
yq <- normLibSizes(DGEList(q$counts, group = q$group))
write_ref("ql_counts", unname(q$counts))
write_ref("ql_group", q$group)
write_ref("ql_norm_factors", yq$samples$norm.factors)
X <- model.matrix(~q$group)
write_ref("pearson", estimateGLMCommonDisp(yq, X, method = "Pearson")$common.dispersion)
write_ref("deviance", estimateGLMCommonDisp(yq, X, method = "deviance")$common.dispersion)
write_ref("deviance_robust", estimateGLMCommonDisp(yq$counts, X, offset = getOffset(yq), method = "deviance", robust = TRUE))
write_ref("pearson_sim", estimateGLMCommonDisp(y, method = "Pearson")$common.dispersion)

# --- estimateGLMTrendedDisp. The bin methods jitter AveLogCPM with runif():
#     the draws are recorded and replayed in Julia
npos <- sum(rowSums(q$counts) > 0)
set.seed(73); u <- runif(npos)
write_ref("jitter", u)
set.seed(73); write_ref("trend_bin_spline", estimateGLMTrendedDisp(yq, X, method = "bin.spline")$trended.dispersion)
set.seed(73); write_ref("trend_bin_loess", estimateGLMTrendedDisp(yq, X, method = "bin.loess")$trended.dispersion)
set.seed(73); write_ref("trend_auto", estimateGLMTrendedDisp(yq, X)$trended.dispersion)
set.seed(73); cw <- cutWithMinN(aveLogCPM(yq)[rowSums(q$counts) > 0], intervals = 11, min.n = 50)
write_ref("cut_group", cw$group)
write_ref("cut_breaks", cw$breaks)
set.seed(74); write_ref("trend_sim_bin", estimateGLMTrendedDisp(y, method = "bin.spline")$trended.dispersion)
set.seed(74); write_ref("jitter_sim", runif(sum(rowSums(counts) > 0)))
pw <- dispCoxReidPowerTrend(counts, model.matrix(~d$group), offset = getOffset(y))
write_ref("trend_power", pw$dispersion)
write_ref("trend_power_par", c(pw$par, pw$value, pw$counts[1]))
sp <- dispCoxReidSplineTrend(counts, model.matrix(~d$group), offset = getOffset(y))
write_ref("trend_spline", sp$dispersion)
write_ref("trend_spline_par", c(sp$par, sp$value, sp$counts[1]))

# --- estimateGLMRobustDisp (one bin.loess trend per iteration, plus the start)
yr <- estimateGLMTrendedDisp(yq, X, method = "bin.loess")
set.seed(75); ur <- runif(npos * 3)
write_ref("jitter_robust", ur)
set.seed(75); rb <- estimateGLMRobustDisp(yq, X, maxit = 2)
write_ref("robust_weights", rb$weights)
write_ref("robust_trended", rb$trended.dispersion)
write_ref("robust_tagwise", rb$tagwise.dispersion)
set.seed(75); rb2 <- estimateGLMRobustDisp(yq, X, maxit = 2, update.trend = FALSE, residual.type = "deviance")
write_ref("robust_dev_tagwise", rb2$tagwise.dispersion)
