# Phase 5: the classic pipeline (pseudo-counts, conditional likelihood
# dispersions, exact tests) and the R maths behind it.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# --- R maths: lgamma, dnbinom, dbinom, pbinom, pgamma, qgamma, qnorm
x <- c(1e-310, 1e-8, 0.3, 0.5, 1, 1.7, 2, 3.5, 5.2, 7.9, 10, 10.5, 12.3, 23.6, 50, 50.5, 171, 300.2, 4934721,
	1e18, -0.5, -3.7, -12.3)
write_ref("lg_x", x)
write_ref("lgamma", lgamma(x))
write_ref("gamma", gamma(x[x < 171.6]))
nb <- expand.grid(x = c(0, 1, 3, 10, 57, 600, 1e4), size = c(0.3, 1, 2.5, 13.7, 1e3, 1e9), mu = c(0.01, 2, 45.5, 1e4))
write_ref("nb_grid", nb)
write_ref("dnbinom_mu", dnbinom(nb$x, size = nb$size, mu = nb$mu))
write_ref("dnbinom_prob", dnbinom(nb$x, size = nb$size, prob = nb$size / (nb$size + nb$mu)))
bb <- expand.grid(x = c(0, 1, 3, 7, 20), n = c(20, 31), p = c(0.01, 0.3, 0.5, 0.77))
write_ref("bb_grid", bb)
write_ref("dbinom", dbinom(bb$x, bb$n, bb$p))
write_ref("pbinom", pbinom(bb$x, bb$n, bb$p))
gg <- expand.grid(x = c(1e-5, 0.3, 2, 7.5, 40, 200, 1200), shape = c(0.05, 0.8, 3, 41.2, 1500), scale = c(0.7, 3))
write_ref("pg_grid", gg)
write_ref("pgamma_logupper", pgamma(gg$x, gg$shape, scale = gg$scale, lower.tail = FALSE, log.p = TRUE))
write_ref("pgamma_loglower", pgamma(gg$x, gg$shape, scale = gg$scale, log.p = TRUE))
qq <- expand.grid(lp = c(-1500, -800, -60, -5, -1.2, -0.3, -1e-4, -1e-30), shape = c(0.05, 0.8, 3, 41.2, 1500),
	scale = c(1, 3.3))
write_ref("qg_grid", qq)
write_ref("qgamma_logupper", qgamma(qq$lp, qq$shape, scale = qq$scale, lower.tail = FALSE, log.p = TRUE))
write_ref("qgamma_loglower", qgamma(qq$lp, qq$shape, scale = qq$scale, log.p = TRUE))
write_ref("qnorm_far", qnorm(c(-1e6, -5000, -900, -730, -100), mean = 3, sd = 2, lower.tail = FALSE, log.p = TRUE))

# --- Pseudo-counts
d <- sim_data()
counts <- d$counts
write_ref("counts", counts)
write_ref("group", d$group)
y <- normLibSizes(DGEList(counts, group = d$group))
write_ref("norm_factors", y$samples$norm.factors)
lib <- y$samples$lib.size * y$samples$norm.factors
set.seed(61)
im <- matrix(rgamma(60, 2, 0.05), 10, 6)
im[1, 1] <- 0
om <- im * 1.7
om[2, 2] <- 0
qx <- matrix(rnbinom(60, mu = im + 0.1, size = 3), 10, 6)
qx[3, ] <- 0
write_ref("q2q_x", qx)
write_ref("q2q_in", im)
write_ref("q2q_out", om)
write_ref("q2q", q2qnbinom(qx, input.mean = im, output.mean = om, dispersion = 0.2))
write_ref("q2q_vec", q2qnbinom(qx, input.mean = im, output.mean = om, dispersion = seq(0.01, 0.5, length.out = 10)))
write_ref("q2q_pois", q2qnbinom(qx, input.mean = im, output.mean = om))
eq <- equalizeLibSizes(counts, group = d$group, dispersion = 0.1, lib.size = lib)
write_ref("eq_pseudo", eq$pseudo.counts)
write_ref("eq_lib", eq$pseudo.lib.size)
write_ref("eq_default", equalizeLibSizes(counts)$pseudo.counts)

# --- Conditional likelihoods
ys <- splitIntoGroups(eq$pseudo.counts[1:40, ], group = d$group)
for(k in 0:2) write_ref(paste0("cll_size_der", k), condLogLikDerSize(ys[[1]], 7.5, der = k))
write_ref("cll_size_vec", condLogLikDerSize(ys[[2]], seq(1, 20, length.out = 40), der = 0))
for(k in 0:2) write_ref(paste0("cll_delta_der", k), condLogLikDerDelta(ys[[2]], 0.15, der = k))
write_ref("cll_common", sapply(c(0.01, 0.1, 0.4), function(dl) commonCondLogLikDerDelta(ys, dl, der = 0)))
write_ref("cll_weighted", sapply(c(1, 7, 40), function(tg) weightedCondLogLikDerDelta(ys, 0.08, tg, prior.n = 4)))
# The optimization inside estimateCommonDisp, on R's pseudo-counts
ysel <- splitIntoGroups(eq$pseudo.counts[rowSums(counts) > 5, ], group = d$group)
write_ref("cd_opt_same_input", optimize(commonCondLogLikDerDelta, interval = c(1e-4, 100/101), tol = 1e-6,
	maximum = TRUE, y = ysel, der = 0)$maximum)

# --- estimateCommonDisp, estimateTagwiseDisp
yc <- estimateCommonDisp(y)
write_ref("cd_common", yc$common.dispersion)
write_ref("cd_pseudo", yc$pseudo.counts)
write_ref("cd_pseudo_lib", yc$pseudo.lib.size)
write_ref("cd_AveLogCPM", yc$AveLogCPM)
write_ref("cd_matrix", estimateCommonDisp(counts, group = d$group, lib.size = lib, rowsum.filter = 20))
s <- sparse_data()
ys8 <- normLibSizes(DGEList(s$counts, group = s$group))
write_ref("sparse_counts", s$counts)
write_ref("sparse_group", s$group)
write_ref("sparse_norm_factors", ys8$samples$norm.factors)
write_ref("cd_sparse", estimateCommonDisp(ys8)$common.dispersion)
group3 <- factor(c("a", "a", "a", "b", "b", "c", "c", "c"))
write_ref("group3", group3)
ys3 <- normLibSizes(DGEList(s$counts, group = group3))
write_ref("sparse3_norm_factors", ys3$samples$norm.factors)
write_ref("cd_sparse3", estimateCommonDisp(ys3)$common.dispersion)

yt <- estimateTagwiseDisp(yc)
write_ref("td_movingave", yt$tagwise.dispersion)
write_ref("td_prior_n", yt$prior.n)
write_ref("td_span", yt$span)
write_ref("td_loess", estimateTagwiseDisp(yc, trend = "loess")$tagwise.dispersion)
write_ref("td_none", estimateTagwiseDisp(yc, trend = "none", prior.df = 5, grid.length = 21, grid.range = c(-8, 8))$tagwise.dispersion)
ysub <- yc[1:30, ]
write_ref("td_optimize", estimateTagwiseDisp(ysub, trend = "none", method = "optimize")$tagwise.dispersion)
write_ref("td_sparse3", estimateTagwiseDisp(estimateCommonDisp(ys3), span = 0.4)$tagwise.dispersion)
write_ref("maxquad", maximizeQuadratic(rbind(c(1, 3, 2, 0), c(5, 1, 0, -1), c(0, 1, 2, 3), c(1, 2, 2.5, 2.4))))

# --- estimateDisp, classic mode
put_ed <- function(name, e) {
	write_ref(paste0(name, "_common"), e$common.dispersion)
	if(!is.null(e$trended.dispersion)) write_ref(paste0(name, "_trended"), e$trended.dispersion)
	write_ref(paste0(name, "_tagwise"), e$tagwise.dispersion)
	write_ref(paste0(name, "_prior_df"), e$prior.df)
}
put_ed("edc", suppressMessages(estimateDisp(y)))
put_ed("edc_none", suppressMessages(estimateDisp(y, trend.method = "none", min.row.sum = 0)))
put_ed("edc_movingave", suppressMessages(estimateDisp(y, trend.method = "movingave")))
put_ed("edc_robust", suppressMessages(estimateDisp(y, robust = TRUE)))
put_ed("edc_sparse3", suppressMessages(estimateDisp(ys3)))

# --- binomTest and the exact tests
set.seed(62)
b1 <- c(0, 3, 10, 50, 8000, 20000, 7, 0)
b2 <- c(0, 9, 10, 20, 7600, 21000, 1, 5)
write_ref("b1", b1)
write_ref("b2", b2)
write_ref("binom_half", binomTest(b1, b2, p = 0.5))
write_ref("binom", binomTest(b1, b2))
write_ref("binom_p", binomTest(b1, b2, n1 = 1e5, n2 = 3e5))
yy1 <- eq$pseudo.counts[, 1:3]
yy2 <- eq$pseudo.counts[, 4:6]
write_ref("etdt", exactTestDoubleTail(yy1, yy2, dispersion = 0.1))
write_ref("etdt_big", exactTestDoubleTail(yy1, yy2, dispersion = 0.1, big.count = 200))
write_ref("etba", exactTestBetaApprox(yy1, yy2, dispersion = 0.1))
write_ref("etdev", exactTestByDeviance(eq$pseudo.counts[, 1:2], yy2, dispersion = 0.1))

put_et <- function(name, et) {
	write_ref(paste0(name, "_table"), et$table)
	write_ref(paste0(name, "_comparison"), et$comparison)
}
put_et("et_common", exactTest(yc))
put_et("et_tagwise", exactTest(yt))
put_et("et_trended_disp", exactTest(yt, dispersion = "common", pair = c("B", "A")))
put_et("et_numeric", exactTest(yt, dispersion = seq(0.05, 0.2, length.out = nrow(yt))))
put_et("et_big", exactTest(yt, big.count = 100))
put_et("et_prior", exactTest(yt, prior.count = 2))
put_et("et_poisson", exactTest(yt, dispersion = 0))
et <- exactTest(yt)
write_ref("et_top", topTags(et)$table)
write_ref("et_top_holm", topTags(et, n = 20, adjust.method = "holm", sort.by = "logFC")$table)
# decideTests on a DGEExact loses the direction in edgeR 5.0.0 (it looks for
# object$dispersion); with that set, the intended result
et_fixed <- et
et_fixed$dispersion <- 0.1
write_ref("et_decide", as.vector(decideTests(et_fixed)))
write_ref("et_decide_lfc", as.vector(decideTests(et_fixed, lfc = 1)))
write_ref("et_decide_bug", as.vector(decideTests(et)))

# Unequal group sizes: deviance and small-p rejection regions
g2 <- factor(c("A", "A", "B", "B", "B", "B"))
yu <- estimateCommonDisp(normLibSizes(DGEList(counts, group = g2)))
write_ref("unequal_norm_factors", yu$samples$norm.factors)
write_ref("unequal_common", yu$common.dispersion)
put_et("et_deviance", exactTest(yu, rejection.region = "deviance"))
write_ref("et_smallp_bug", exactTest(yu, rejection.region = "smallp")$table$PValue)
# exactTestBySmallP returns min(pvals, 1); with pmin, as intended
smallp <- edgeR:::exactTestBySmallP
fixed <- smallp
src <- deparse(body(smallp))
stopifnot(sum(src == "    min(pvals, 1)") == 1)
src[src == "    min(pvals, 1)"] <- "    pmin(pvals, 1)"
body(fixed) <- parse(text = paste(src, collapse = "\n"))[[1]]
assignInNamespace("exactTestBySmallP", fixed, "edgeR")
put_et("et_smallp", exactTest(yu, rejection.region = "smallp"))
assignInNamespace("exactTestBySmallP", smallp, "edgeR")
put_et("et_three", exactTest(estimateCommonDisp(ys3), pair = c(1, 3)))

# --- The User's Guide classic workflow
yg <- DGEList(counts, group = d$group)
keep <- filterByExpr(yg)
yg <- normLibSizes(yg[keep, , keep.lib.sizes = FALSE])
yg <- suppressMessages(estimateDisp(yg))
write_ref("ug_keep", unname(keep))
write_ref("ug_common", yg$common.dispersion)
write_ref("ug_tagwise", yg$tagwise.dispersion)
etg <- exactTest(yg)
write_ref("ug_top", topTags(etg)$table)
write_ref("ug_top_all", topTags(etg, n = Inf)$table)
