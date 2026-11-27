# Phase 3: dispersion estimation and its building blocks.
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- sim_data()
s <- sparse_data()
counts <- d$counts
write_ref("counts", counts)
write_ref("group", d$group)
write_ref("sparse_counts", s$counts)
write_ref("sparse_group", s$group)

# --- maximizeInterpolant: interior maxima, maxima at either end, flat rows
set.seed(31)
theta <- seq(-10, 10, length.out = 21)
ll <- t(sapply(c(-12, -9.5, -3.3, 0, 0.4, 7.7, 9.9, 15), function(m) -(theta - m)^2 / 7)) +
	matrix(rnorm(8 * 21, sd = 0.01), 8)
ll <- rbind(ll, rep(1, 21))
write_ref("mi_theta", theta)
write_ref("mi_loglik", ll)
write_ref("mi", maximizeInterpolant(theta, ll))

# --- adjustedProfileLik
y20 <- counts[1:60, ]
X2 <- model.matrix(~d$group)
cov <- c(1.2, 0.3, -0.5, 0.8, -1.1, 0.4)
X3 <- unname(cbind(X2, cov))
off <- matrix(log(colSums(counts)), 60, 6, byrow = TRUE)
set.seed(32)
w <- matrix(runif(60 * 6, 0.5, 2), 60, 6)
write_ref("X3", X3)
write_ref("w", w)
write_ref("apl_oneway", adjustedProfileLik(0.1, y20, X2, off))
write_ref("apl_lev", adjustedProfileLik(seq(0.01, 0.5, length.out = 60), y20, X3, off))
write_ref("apl_weighted", adjustedProfileLik(0.1, y20, X3, off, weights = w))
write_ref("apl_noadjust", adjustedProfileLik(0.1, y20, X3, off, adjust = FALSE))
a <- adjustedProfileLik(0.2, y20, X3, off, get.coef = TRUE)
write_ref("apl_coef_apl", a$apl)
write_ref("apl_coef_beta", unname(a$beta))
write_ref("apl_start", adjustedProfileLik(0.3, y20, X3, off, start = a$beta))

# --- smoothers on a likelihood-like matrix against a covariate with ties
set.seed(33)
x <- round(rnorm(150, 5, 2), 1)
Y <- sapply(1:7, function(j) sin(x / (j + 1)) * j + rnorm(150, sd = 0.3))
lw <- runif(150, 0.5, 1.5)
write_ref("sm_x", x)
write_ref("sm_y", Y)
write_ref("sm_w", lw)
for(deg in 0:3) write_ref(paste0("locfit_deg", deg), locfitByCol(Y, x, span = 0.4, degree = deg))
write_ref("locfit_weighted", locfitByCol(Y, x, weights = lw, span = 0.3, degree = 1))
write_ref("locfit_span1", locfitByCol(Y, x, span = 1.2, degree = 0))
lo <- loessByCol(Y, x, span = 0.3)
write_ref("loess_fitted", unname(lo$fitted.values))
write_ref("loess_leverages", unname(lo$leverages))
write_ref("movave", movingAverageByCol(Y, width = 11))
write_ref("movave_short", movingAverageByCol(Y, width = 11, full.length = FALSE))

# --- WLEB on the grid likelihoods
wl <- t(sapply(seq(-4, 4, length.out = 150), function(m) -(theta - m)^2 / 10)) +
	matrix(rnorm(150 * 21, sd = 0.2), 150)
write_ref("wleb_loglik", wl)
for(tm in c("locfit", "loess", "movingave", "locfit.mixed", "none")) {
	o <- WLEB(theta, wl, prior.n = 3, covariate = x, trend.method = tm, m0.out = TRUE)
	write_ref(paste0("wleb_", gsub(".", "_", tm, fixed = TRUE), "_overall"), o$overall)
	write_ref(paste0("wleb_", gsub(".", "_", tm, fixed = TRUE), "_trend"), o$trend)
	write_ref(paste0("wleb_", gsub(".", "_", tm, fixed = TRUE), "_individual"), o$individual)
	write_ref(paste0("wleb_", gsub(".", "_", tm, fixed = TRUE), "_span"), o$span)
}
write_ref("wleb_legacy_span", WLEB(theta, wl, covariate = x, legacy.span = TRUE)$span)

# --- residual df with exact zeros
z <- matrix(FALSE, 7, 6)
z[2, 1:3] <- TRUE; z[3, 4:6] <- TRUE; z[4, ] <- TRUE; z[5, c(1, 4)] <- TRUE; z[6, 1:3] <- TRUE; z[7, 1:5] <- TRUE
write_ref("zero", z)
write_ref("residdf", edgeR:::.residDF(z, X3))

# --- limma building blocks
v <- c(0.5, 1, 2, 5, 10, 50, 100, 1e4, 1e7, 2e7, 1e-7, 0.01)
write_ref("tgi_x", v)
write_ref("tgi", limma::trigammaInverse(v))
write_ref("lmdg_x", c(0.1, 0.5, 1, 2.5, 4.99, 5, 7, 50, 1e3))
write_ref("lmdg", statmod::logmdigamma(c(0.1, 0.5, 1, 2.5, 4.99, 5, 7, 50, 1e3)))
nb <- splines::ns(x, df = 4, intercept = TRUE)
write_ref("ns_basis", unname(nb[, ]))
write_ref("ns_predict", unname(predict(nb, newx = c(-3, 0.5, 5, 9.7, 14))))
write_ref("ns_noint", unname(splines::ns(x, df = 3)[, ]))
lf <- lm.fit(nb[, ], Y[, 1])
write_ref("lmfit_coef", unname(lf$coefficients))
write_ref("lmfit_effects", unname(lf$effects))
write_ref("lmfit_fitted", unname(lf$fitted.values))
write_ref("wlowess", limma::weightedLowess(x, Y[, 2], lw, span = 0.3, iterations = 1)$fitted)
write_ref("loessfit", limma::loessFit(Y[, 3], x, weights = lw, span = 0.4, iterations = 1)$fitted)
write_ref("loessfit_small", limma::loessFit(Y[1:6, 3], x[1:6], weights = lw[1:6], span = 0.3)$fitted)

set.seed(34)
s2 <- rchisq(150, df = 4) / 4 * exp(x / 5)
df_eq <- rep(4, 150)
df_uneq <- rep(c(4, 3, 2, 4, 4), 30)
df_zero <- df_eq
df_zero[c(5, 77)] <- 0
write_ref("sv_s2", s2)
write_ref("sv_df_uneq", df_uneq)
write_ref("sv_df_zero", df_zero)
put_sv <- function(name, f) {
	write_ref(paste0(name, "_df_prior"), f$df.prior)
	write_ref(paste0(name, "_var_prior"), f$var.prior)
	write_ref(paste0(name, "_var_post"), f$var.post)
}
put_sv("sv_eq", limma::squeezeVar(s2, df_eq))
put_sv("sv_eq_cov", limma::squeezeVar(s2, df_eq, covariate = x))
put_sv("sv_zero_cov", limma::squeezeVar(s2, df_zero, covariate = x))
put_sv("sv_uneq", limma::squeezeVar(s2, df_uneq))
put_sv("sv_uneq_cov", limma::squeezeVar(s2, df_uneq, covariate = x))

# --- estimateDisp (GLM mode)
y <- normLibSizes(DGEList(counts, group = d$group))
write_ref("norm_factors", y$samples$norm.factors)
put_ed <- function(name, e, tagwise = TRUE) {
	write_ref(paste0(name, "_common"), e$common.dispersion)
	if(!is.null(e$trended.dispersion)) write_ref(paste0(name, "_trended"), e$trended.dispersion)
	if(tagwise) {
		write_ref(paste0(name, "_tagwise"), e$tagwise.dispersion)
		write_ref(paste0(name, "_prior_df"), e$prior.df)
		if(!is.null(e$span)) write_ref(paste0(name, "_span"), e$span)
	}
}
ed <- estimateDisp(y, X2)
put_ed("ed", ed)
write_ref("ed_AveLogCPM", ed$AveLogCPM)
for(tm in c("loess", "movingave", "locfit.mixed"))
	put_ed(paste0("ed_", gsub(".", "_", tm, fixed = TRUE)), estimateDisp(y, X2, trend.method = tm))
put_ed("ed_none", estimateDisp(y, X2, trend.method = "none", min.row.sum = 0))
put_ed("ed_priordf", estimateDisp(y, X2, prior.df = 5))
put_ed("ed_notagwise", estimateDisp(y, X2, tagwise = FALSE), tagwise = FALSE)
put_ed("ed_grid", estimateDisp(y, X2, grid.length = 31, grid.range = c(-8, 6), span = 0.5))
put_ed("ed_legacy", estimateDisp(y, X2, legacy.span = TRUE))
put_ed("ed_cov", estimateDisp(y, X3))
yw <- y
yw$weights <- w[rep(1:60, length.out = 200), ]
write_ref("weights200", yw$weights)
put_ed("ed_weighted", estimateDisp(yw, X2))
yo <- y
yo$offset <- matrix(log(y$samples$lib.size * y$samples$norm.factors), 200, 6, byrow = TRUE) +
	matrix(rnorm(1200, sd = 0.05), 200, 6)
write_ref("offset200", yo$offset)
put_ed("ed_offset", estimateDisp(yo, X2))

ys <- normLibSizes(DGEList(s$counts, group = s$group))
write_ref("sparse_norm_factors", ys$samples$norm.factors)
Xs <- model.matrix(~s$group)
put_ed("eds", estimateDisp(ys, Xs))
group3 <- factor(c("a", "a", "a", "b", "b", "c", "c", "c"))
write_ref("group3", group3)
put_ed("eds3", estimateDisp(ys, model.matrix(~group3)))
put_ed("eds_loess", estimateDisp(ys, Xs, trend.method = "loess"))

# --- estimateGLMCommonDisp and estimateGLMTagwiseDisp
yc <- estimateGLMCommonDisp(y, X2)
write_ref("glmcommon", yc$common.dispersion)
write_ref("glmcommon_AveLogCPM", yc$AveLogCPM)
write_ref("glmcommon_cov", estimateGLMCommonDisp(y, X3)$common.dispersion)
write_ref("glmcommon_subset", estimateGLMCommonDisp(y, X2, subset = 50)$common.dispersion)
write_ref("glmcommon_sparse", estimateGLMCommonDisp(ys, Xs)$common.dispersion)
yt <- estimateGLMTagwiseDisp(yc, X2)
write_ref("glmtagwise", yt$tagwise.dispersion)
write_ref("glmtagwise_span", yt$span)
yc2 <- yc
yc2$trended.dispersion <- yc$common.dispersion * exp((yc$AveLogCPM - mean(yc$AveLogCPM)) / 20)
write_ref("trended_input", yc2$trended.dispersion)
write_ref("glmtagwise_trend", estimateGLMTagwiseDisp(yc2, X2)$tagwise.dispersion)
write_ref("glmtagwise_prior", estimateGLMTagwiseDisp(yc, X3, prior.df = 3)$tagwise.dispersion)
write_ref("glmtagwise_sparse", estimateGLMTagwiseDisp(estimateGLMCommonDisp(ys, Xs), Xs)$tagwise.dispersion)

# The prior-df step of estimateDisp(y, X3) with R's exact inputs, to test
# squeezeVar apart from the rounding noise the GLM fits pass on
e <- estimateDisp(y, X3, tagwise = FALSE)
sel <- rowSums(y$counts) >= 5
gf <- glmFit(y$counts[sel, ], X3, offset = getOffset(y), dispersion = e$trended.dispersion[sel], prior.count = 0)
dfr <- edgeR:::.residDF(gf$counts < 1e-4 & gf$fitted.values < 1e-4, X3)
pd_s2 <- pmax(ifelse(dfr == 0, 0, gf$deviance / dfr), 0)
pd_cov <- aveLogCPM(y$counts, lib.size = y$samples$lib.size * y$samples$norm.factors, dispersion = e$common.dispersion)[sel]
write_ref("pd_s2", pd_s2)
write_ref("pd_df", dfr)
write_ref("pd_cov", pd_cov)
write_ref("pd_df_prior", limma::squeezeVar(pd_s2, dfr, covariate = pd_cov)$df.prior)
