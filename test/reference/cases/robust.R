# Phase 4: limma's robust empirical Bayes estimators, contrastAsCoef and
# zscoreT, estimateDisp(robust = TRUE), and the R numerics they need
# (distribution functions, lowess, uniroot, Gaussian quadrature).
#
# SPDX-License-Identifier: GPL-2.0-or-later

# --- Distribution functions
x <- c(1e-8, 1e-3, 0.05, 0.5, 1, 2, 3.7, 10, 55, 300)
d1 <- c(1, 2, 3.3, 7)
d2 <- c(0.7, 2.5, 10, 55.5, 1000, 3e5, Inf)
g <- expand.grid(x = x, d1 = d1, d2 = d2)
write_ref("pf_grid", g)
write_ref("pf_upper", pf(g$x, g$d1, g$d2, lower.tail = FALSE))
write_ref("pf_lower", pf(g$x, g$d1, g$d2))
write_ref("pf_logupper", pf(g$x, g$d1, g$d2, lower.tail = FALSE, log.p = TRUE))
write_ref("pf_loglower", pf(g$x, g$d1, g$d2, log.p = TRUE))
write_ref("df_density", df(g$x, g$d1, g$d2))
p <- c(1e-100, 1e-20, 1e-8, 0.001, 0.05, 0.3, 0.5, 0.9, 0.95, 0.999999)
h <- expand.grid(p = p, d1 = d1, d2 = d2)
write_ref("qf_grid", h)
write_ref("qf_upper", qf(h$p, h$d1, h$d2, lower.tail = FALSE))
write_ref("qf_lower", qf(h$p, h$d1, h$d2))
write_ref("qf_logupper", qf(log(h$p), h$d1, h$d2, lower.tail = FALSE, log.p = TRUE))
z <- c(-40, -38.5, -20, -8, -5.5, -3, -1, -1e-3, 0, 0.3, 0.67, 2, 6, 9, 30)
write_ref("z", z)
write_ref("pnorm", pnorm(z))
write_ref("pnorm_upper", pnorm(z, lower.tail = FALSE))
write_ref("pnorm_log", pnorm(z, log.p = TRUE))
write_ref("dnorm", dnorm(z))
pp <- c(1e-300, 1e-100, 1e-20, 1e-8, 1e-3, 0.05, 0.3, 0.5, 0.7, 0.99, 1 - 1e-9)
write_ref("pp", pp)
write_ref("qnorm", qnorm(pp))
write_ref("qnorm_upper", qnorm(pp, lower.tail = FALSE))
write_ref("qnorm_log", qnorm(log(pp), lower.tail = FALSE, log.p = TRUE))
tt <- expand.grid(t = c(-3, 0.01, 0.5, 1, 2.5, 7, 30, 200), df = c(0.5, 1, 3, 10.5, 100, 1e6))
write_ref("pt_grid", tt)
write_ref("pt_upper", pt(tt$t, tt$df, lower.tail = FALSE))
write_ref("pt_logupper", pt(tt$t, tt$df, lower.tail = FALSE, log.p = TRUE))
cq <- expand.grid(p = pp, df = c(0.5, 1, 3, 10.5, 100, 1e6))
write_ref("qchisq_grid", cq)
write_ref("qchisq_lower", qchisq(cq$p, cq$df))
write_ref("qchisq_upper", qchisq(cq$p, cq$df, lower.tail = FALSE))

# --- lowess and unweighted loessFit
set.seed(5)
lx <- round(rnorm(300), 1)
ly <- sin(lx) + rnorm(300, sd = 0.3)
ly[c(5, 50)] <- 8
write_ref("lx", lx)
write_ref("ly", ly)
write_ref("lowess", lowess(lx, ly)$y)
write_ref("lowess_f03", lowess(lx, ly, f = 0.3, iter = 0)$y)
write_ref("lowess_small", lowess(lx[1:7], ly[1:7], f = 0.2)$y)
write_ref("loessfit_unweighted", limma::loessFit(ly, lx, span = 0.4)$fitted)
write_ref("loessfit_equal", limma::loessFit(ly, lx, weights = rep(2, 300), span = 0.4)$fitted)

# --- uniroot and Gaussian quadrature
u1 <- uniroot(function(v) cos(v) - v, c(0, 1), tol = 1e-10)
u2 <- uniroot(function(v) log(v) + v^3 - 4, c(0.01, 100), tol = 1e-8)
write_ref("uniroot", c(u1$root, u1$iter, u2$root, u2$iter))
gq <- statmod::gauss.quad.prob(128, dist = "uniform")
write_ref("gq_nodes", gq$nodes)
write_ref("gq_weights", gq$weights)

# --- contrastAsCoef and zscoreT
group <- factor(rep(c("A", "B", "C"), each = 3))
X <- model.matrix(~group + factor(rep(1:3, 3)))
put_cac <- function(name, r) {
	write_ref(paste0(name, "_design"), unname(r$design))
	write_ref(paste0(name, "_coef"), r$coef)
}
put_cac("cac_vec", limma::contrastAsCoef(X, c(0, -1, 1, 0, 0)))
put_cac("cac_mat", limma::contrastAsCoef(X, cbind(c(0, 1, 0, 0, 0), c(0, -1, 1, 0.5, 0))))
put_cac("cac_last", limma::contrastAsCoef(X, cbind(c(0, 1, 0, 0, 0), c(0, -1, 1, 0, 0)), first = FALSE))
put_cac("cac_rankdef", limma::contrastAsCoef(X, cbind(c(0, 1, -1, 0, 0), c(0, -2, 2, 0, 0), c(1, 0, 0, 0, 0))))
zt <- expand.grid(x = c(-12, -2, -0.3, 0, 0.1, 1.5, 4, 9, 40), df = c(1, 2.5, 7, 30, 1e4))
write_ref("zt_grid", zt)
write_ref("zscoreT", limma::zscoreT(zt$x, zt$df))

# --- Robust F distribution fits
set.seed(51)
n <- 400
cov <- sort(runif(n, 0, 10))
s2 <- rchisq(n, df = 4) / 4 * exp(cov / 6) * 0.8 * 7 / rchisq(n, df = 7)
s2[c(10, 120, 300)] <- s2[c(10, 120, 300)] * 40
s2[c(55, 250)] <- s2[c(55, 250)] / 50
write_ref("rb_cov", cov)
write_ref("rb_s2", s2)
df_uneq <- rep(c(4, 4, 3, 2, 4), length.out = n)
write_ref("rb_df_uneq", df_uneq)
df_zero <- rep(4, n)
df_zero[c(7, 77, 177)] <- 0
write_ref("rb_df_zero", df_zero)
s2_chisq <- rchisq(n, df = 4) / 4
write_ref("rb_s2_chisq", s2_chisq)
put_rob <- function(name, f) {
	write_ref(paste0(name, "_scale"), f$scale)
	write_ref(paste0(name, "_df2"), f$df2)
	if(!is.null(f$df2.shrunk)) write_ref(paste0(name, "_df2_shrunk"), f$df2.shrunk)
}
put_rob("ffr", limma::fitFDistRobustly(s2, df1 = 4))
put_rob("ffr_cov", limma::fitFDistRobustly(s2, df1 = 4, covariate = cov))
put_rob("ffr_uneq", limma::fitFDistRobustly(s2, df1 = df_uneq))
put_rob("ffr_uneq_cov", limma::fitFDistRobustly(s2, df1 = df_uneq, covariate = cov))
put_rob("ffr_zero_cov", limma::fitFDistRobustly(s2, df1 = df_zero, covariate = cov))
put_rob("ffr_chisq", limma::fitFDistRobustly(s2_chisq, df1 = 4))
# Less variable than chi-square, so the prior df are infinite, plus two outliers
set.seed(52)
s2_inf <- sample((qchisq(ppoints(n), 4) / 4)^0.9)
s2_inf[c(3, 99)] <- s2_inf[c(3, 99)] * 30
write_ref("rb_s2_inf", s2_inf)
put_rob("ffr_inf", limma::fitFDistRobustly(s2_inf, df1 = 4))
put_rob("ffr_wtp", limma::fitFDistRobustly(s2, df1 = 4, winsor.tail.p = c(0.1, 0.2)))
df_frac <- df_uneq + rep(c(0, 0.3, 0.71), length.out = n)
write_ref("rb_df_frac", df_frac)
put_rob("ffu_robust", limma::fitFDistUnequalDF1(s2, df1 = df_frac, robust = TRUE))
put_rob("ffu_robust_cov", limma::fitFDistUnequalDF1(s2, df1 = df_frac, covariate = cov, robust = TRUE))
put_rob("ffu_robust_none", limma::fitFDistUnequalDF1(s2_chisq, df1 = df_frac, robust = TRUE))
put_sv <- function(name, f) {
	write_ref(paste0(name, "_df_prior"), f$df.prior)
	write_ref(paste0(name, "_var_prior"), f$var.prior)
	write_ref(paste0(name, "_var_post"), f$var.post)
}
put_sv("sv_robust_legacy", limma::squeezeVar(s2, df_uneq, covariate = cov, robust = TRUE))
put_sv("sv_robust_new", limma::squeezeVar(s2, df_frac, covariate = cov, robust = TRUE))

# --- estimateDisp(robust = TRUE)
q <- ql_data()
y <- normLibSizes(DGEList(q$counts, group = q$group))
write_ref("ql_norm_factors", y$samples$norm.factors)
design <- model.matrix(~q$group)
e <- estimateDisp(y, design, robust = TRUE)
write_ref("ed_robust_common", e$common.dispersion)
write_ref("ed_robust_trended", e$trended.dispersion)
write_ref("ed_robust_tagwise", e$tagwise.dispersion)
write_ref("ed_robust_prior_df", e$prior.df)
write_ref("ed_robust_prior_n", e$prior.n)
e2 <- estimateDisp(y, design, robust = TRUE, prior.df = 4)
write_ref("ed_robust_fixed_tagwise", e2$tagwise.dispersion)
write_ref("ed_robust_fixed_prior_df", e2$prior.df)
