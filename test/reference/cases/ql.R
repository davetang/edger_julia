# Phase 4: quasi-likelihood fits and tests (glmQLFit, glmQLFTest, glmTreat)
# and the C code behind them.
#
# SPDX-License-Identifier: GPL-2.0-or-later

q <- ql_data()
counts <- q$counts
group <- q$group
batch <- q$batch
ng <- nrow(counts)
write_ref("counts", unname(counts))
write_ref("group", group)
write_ref("batch", batch)
y <- normLibSizes(DGEList(counts, group = group))
write_ref("norm_factors", y$samples$norm.factors)
X <- model.matrix(~group)
XB <- model.matrix(~group + batch)
write_ref("XB", unname(XB))
A <- aveLogCPM(y)
write_ref("AveLogCPM", A)

cmx_disp <- function(y, d) edgeR:::.compressDispersions(y, d)
cmx_w <- function(y, w = NULL) edgeR:::.compressWeights(y, w)
cmx_off <- function(y, o) edgeR:::.compressOffsets(y, offset = o)

# --- Chebyshev weights through compute_adj_vec: two libraries per gene, an
#     intercept-only design, every branch of mu and phi
mu_grid <- c(0, 1e-33, 5e-3, 0.015, 0.1, 0.35, 0.42, 0.45, 0.6, 1.4, 1.6, 2, 3.6, 3.7, 3.9, 4.1, 5, 9, 12,
	21, 26, 33, 45, 55, 70, 90, 150, 300, 1500, 7000)
phi_grid <- c(0.001, 0.05, 0.3, 0.7, 0.75, 1.5, 3.5, 6)
G <- expand.grid(mu = mu_grid, phi = phi_grid)
qmu <- cbind(G$mu, G$mu)
qy <- cbind(floor(G$mu * 1.7), ceiling(G$mu * 0.4))
qw <- matrix(c(0.5, 2), nrow(G), 2, byrow = TRUE)
write_ref("qlw_mu", qmu)
write_ref("qlw_y", qy)
write_ref("qlw_phi", G$phi)
put_adj <- function(name, out) {
	write_ref(paste0(name, "_df"), out$df)
	write_ref(paste0(name, "_dev"), out$deviance)
	write_ref(paste0(name, "_s2"), out$s2)
}
D1 <- matrix(1, 2, 1)
put_adj("qlw", .Call(edgeR:::.cxx_compute_adj_vec, qy, qmu, D1, cmx_disp(qy, G$phi), 1, cmx_w(qy), 1L))
put_adj("qlw_prior", .Call(edgeR:::.cxx_compute_adj_vec, qy, qmu, D1, cmx_disp(qy, G$phi), 1.7, cmx_w(qy, qw), 1L))

# --- compute_adj_vec and compute_ave_qd on real fits
disp_in <- estimateDisp(y, X)$trended.dispersion
write_ref("disp_in", disp_in)
fit0 <- glmFit(y, X, dispersion = disp_in, prior.count = 0)
write_ref("aveqd", .Call(edgeR:::.cxx_compute_ave_qd, y$counts, fit0$fitted.values, X, cmx_disp(y$counts, disp_in), A, cmx_w(y$counts), 1L))
put_adj("adj", .Call(edgeR:::.cxx_compute_adj_vec, y$counts, fit0$fitted.values, X, cmx_disp(y$counts, disp_in), 1.3, cmx_w(y$counts), 1L))
fitB <- glmFit(y, XB, dispersion = 0.1, prior.count = 0)
put_adj("adjB", .Call(edgeR:::.cxx_compute_adj_vec, y$counts, fitB$fitted.values, XB, cmx_disp(y$counts, 0.1), 1.1, cmx_w(y$counts), 1L))

# --- Cox-Reid common dispersion of the top genes
set.seed(41)
W <- matrix(runif(ng * 9, 0.5, 1.5), ng, 9)
write_ref("W", W)
write_ref("crtop", .Call(edgeR:::.cxx_coxreid_disp_top, y$counts, cmx_off(y$counts, getOffset(y)), cmx_w(y$counts), X, A, 0, sqrt(2), 1e-5, TRUE, 1L))
write_ref("crtopB", .Call(edgeR:::.cxx_coxreid_disp_top, y$counts, cmx_off(y$counts, getOffset(y)), cmx_w(y$counts, W), XB, A, 0, sqrt(2), 1e-5, TRUE, 1L))

# --- glmQLFit
put_fit <- function(name, f) {
	write_ref(paste0(name, "_dispersion"), f$dispersion)
	write_ref(paste0(name, "_df_prior"), f$df.prior)
	write_ref(paste0(name, "_s2_prior"), f$s2.prior)
	write_ref(paste0(name, "_s2_post"), f$s2.post)
	write_ref(paste0(name, "_coefficients"), unname(f$coefficients))
	write_ref(paste0(name, "_deviance"), f$deviance)
	if(!is.null(f$average.ql.dispersion)) {
		write_ref(paste0(name, "_aveqd"), f$average.ql.dispersion)
		write_ref(paste0(name, "_df_adj"), f$df.residual.adj)
		write_ref(paste0(name, "_dev_adj"), f$deviance.adj)
	} else {
		write_ref(paste0(name, "_df_zeros"), f$df.residual.zeros)
	}
}
f_default <- glmQLFit(y)
put_fit("fit_default", f_default)
f <- glmQLFit(y, X, dispersion = disp_in)
put_fit("fit", f)
put_fit("fit_robust", glmQLFit(y, X, dispersion = disp_in, robust = TRUE))
put_fit("fit_notrend", glmQLFit(y, X, dispersion = disp_in, abundance.trend = FALSE))
cov <- sin(seq_len(ng) / 7) + seq_len(ng) / 300
write_ref("cov", cov)
put_fit("fit_cov", glmQLFit(y, X, dispersion = disp_in, covariate.trend = cov))
set.seed(42)
offmat <- matrix(getOffset(y), ng, 9, byrow = TRUE) + matrix(rnorm(ng * 9, sd = 0.05), ng, 9)
write_ref("offmat", offmat)
fB <- glmQLFit(counts, design = XB, dispersion = 0.1, offset = offmat, weights = W)
put_fit("fitB", fB)
put_fit("fitB_est", glmQLFit(counts, design = XB, offset = offmat, weights = W))
fl <- glmQLFit(y, X, dispersion = disp_in, legacy = TRUE)
put_fit("fit_legacy", fl)
flr <- glmQLFit(y, X, dispersion = disp_in, legacy = TRUE, robust = TRUE)
put_fit("fit_legacy_robust", flr)

# --- glmQLFTest
# Gene names and logCPM are the same in every table: written in full for a
# few tests only, to keep the references small
slim <- function(tab) {
	tab$logCPM <- NULL
	rownames(tab) <- NULL
	tab
}
put_test <- function(name, t, full = FALSE) {
	write_ref(paste0(name, "_table"), if(full) t$table else slim(t$table))
	write_ref(paste0(name, "_df_total"), t$df.total)
	write_ref(paste0(name, "_comparison"), as.character(t$comparison))
}
put_test("qlf_default", glmQLFTest(f_default))
put_test("qlf", glmQLFTest(f), full = TRUE)
put_test("qlf_name", glmQLFTest(f, coef = "groupB"))
put_test("qlf_two", glmQLFTest(f, coef = 2:3))
put_test("qlf_contrast", glmQLFTest(f, contrast = c(0, -1, 1)))
put_test("qlf_contrasts", glmQLFTest(f, contrast = cbind(c(0, 1, 0), c(0, -1, 1))))
put_test("qlf_upshot", glmQLFTest(f, lfc = 1))
put_test("qlf_treat", glmQLFTest(f, lfc = 1, upshot = FALSE))
put_test("qlf_upshot_two", glmQLFTest(f, coef = 2:3, lfc = 0.5))
put_test("qlf_fc", glmQLFTest(f, contrast = c(0, -1, 1), fc = 1.5))
put_test("qlf_robust", glmQLFTest(glmQLFit(y, X, dispersion = disp_in, robust = TRUE), coef = 2))
put_test("qlfB", glmQLFTest(fB, coef = 3))
put_test("qlfB_upshot", glmQLFTest(fB, coef = 2, lfc = 0.7))
put_test("qlf_legacy", glmQLFTest(fl))
put_test("qlf_legacy_nobound", glmQLFTest(fl, poisson.bound = FALSE))
put_test("qlf_legacy_contrast", glmQLFTest(fl, contrast = c(0, -1, 1)))
put_test("qlf_legacy_robust", glmQLFTest(flr, coef = 2))
write_ref("below_bound", edgeR:::.isBelowPoissonBound(fl))

# --- glmTreat
put_treat <- function(name, t, full = FALSE) {
	write_ref(paste0(name, "_table"), if(full) t$table else slim(t$table))
	write_ref(paste0(name, "_comparison"), as.character(t$comparison))
}
put_treat("treat_ql", glmTreat(f, coef = 2, lfc = 1), full = TRUE)
put_treat("treat_ql_worst", glmTreat(f, coef = 3, lfc = 0.5, null = "worst.case"))
put_treat("treat_ql_contrast", glmTreat(f, contrast = c(0, -1, 1), lfc = log2(1.5)))
put_treat("treat_ql_legacy", glmTreat(fl, coef = 2, lfc = 1, legacy = TRUE))
put_treat("treat_ql_legacy_bound", glmTreat(fl, coef = 3, lfc = log2(1.5)))
fit_lrt <- glmFit(y, X, dispersion = disp_in)
put_treat("treat_lrt", glmTreat(fit_lrt, coef = 2, lfc = 1))
put_treat("treat_lrt_legacy", glmTreat(fit_lrt, coef = 3, lfc = 1, legacy = TRUE))
put_treat("treat_lrt_worst", glmTreat(fit_lrt, coef = 2, lfc = 0.8, null = "worst.case"))
put_treat("treat_lrt_unshrunk", glmTreat(glmFit(y, X, dispersion = disp_in, prior.count = 0), coef = 2, lfc = 1))
put_treat("treat_lrt_levenberg", glmTreat(glmFit(y, XB, dispersion = 0.1), coef = 2, lfc = 0.6))

# --- The User's Guide quasi-likelihood workflow, end to end
yy <- DGEList(counts, group = group)
keep <- filterByExpr(yy)
write_ref("ug_keep", unname(keep))
yy <- yy[keep, , keep.lib.sizes = FALSE]
yy <- normLibSizes(yy)
design <- model.matrix(~0 + group)
yy <- estimateDisp(yy, design, robust = TRUE)
write_ref("ug_common", yy$common.dispersion)
write_ref("ug_trended", yy$trended.dispersion)
write_ref("ug_tagwise", yy$tagwise.dispersion)
write_ref("ug_prior_df", yy$prior.df)
fit <- glmQLFit(yy, design, robust = TRUE)
put_fit("ug_fit", fit)
con <- limma::makeContrasts(groupB - groupA, levels = design)
qlf <- glmQLFTest(fit, contrast = con)
put_test("ug_qlf", qlf, full = TRUE)
write_ref("ug_top", topTags(qlf)$table)
write_ref("ug_decide", as.vector(decideTests(qlf)))
tr <- glmTreat(fit, contrast = con, lfc = log2(1.5))
write_ref("ug_treat_top", topTags(tr, n = 20)$table)
anov <- glmQLFTest(fit, contrast = limma::makeContrasts(groupB - groupA, groupC - groupA, levels = design))
write_ref("ug_anova_top", topTags(anov, n = 15)$table)
