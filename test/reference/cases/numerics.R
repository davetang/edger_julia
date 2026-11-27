# Phase 2: building blocks. R's qr() and qr.qy(), limma's nonEstimable,
# the negative binomial deviance and p.adjust.
#
# SPDX-License-Identifier: GPL-2.0-or-later

# qr(): full rank, rank deficient (pivoting), a single contrast vector
g <- c(0, 0, 0, 1, 1, 1)
cov <- c(1.2, 0.3, -0.5, 0.8, -1.1, 0.4)
mats <- list(
	full = cbind(1, g, cov),
	deficient = cbind(1, g, 1 - g, cov),
	contrast = cbind(c(0, -1, 1)),
	tall = cbind(1, cov, cov^2, c(5, 1, 4, 1, 5, 9)))
for(nm in names(mats)) {
	x <- mats[[nm]]
	q <- qr(x)
	write_ref(paste0("qr_", nm, "_x"), unname(x))
	write_ref(paste0("qr_", nm, "_qr"), unname(q$qr))
	write_ref(paste0("qr_", nm, "_qraux"), q$qraux)
	write_ref(paste0("qr_", nm, "_rank"), q$rank)
	write_ref(paste0("qr_", nm, "_pivot"), q$pivot)
	write_ref(paste0("qr_", nm, "_qy"), qr.qy(q, diag(seq_len(nrow(x)) / 3, nrow(x))))
}
x <- mats$deficient
colnames(x) <- c("(Intercept)", "g", "notg", "cov")
write_ref("nonestimable", limma::nonEstimable(x))
write_ref("nonestimable_unnamed", limma::nonEstimable(unname(x)))

# Negative binomial deviance across the Poisson, NB and gamma branches
d <- sim_data()
y <- d$counts[1:40, ]
mu <- y * 0.9 + 3
disp <- rep(c(0, 5e-5, 0.09, 2, 1e4), length.out = nrow(y))
w <- matrix(seq(0.5, 2, length.out = length(y)), nrow(y))
write_ref("dev_y", y)
write_ref("dev_mu", mu)
write_ref("dev_disp", disp)
write_ref("dev_w", w)
write_ref("deviance", nbinomDeviance(y, mu, dispersion = disp))
write_ref("deviance_weighted", nbinomDeviance(y, mu, dispersion = disp, weights = w))
write_ref("unit_deviance", nbinomUnitDeviance(y, mu, dispersion = disp))
write_ref("deviance_vector", nbinomDeviance(y[1, ], mu[1, ], dispersion = 0.2))

# p.adjust, with ties and NAs
set.seed(42)
p <- c(runif(40)^3, 0.5, 0.5, 0.5, 1e-10, 1e-10, NA, 0.04, NA)
write_ref("p", p)
for(m in c("holm", "hochberg", "hommel", "bonferroni", "BH", "BY", "fdr", "none"))
	write_ref(paste0("padj_", m), p.adjust(p, method = m))
write_ref("padj_hommel_n60", p.adjust(p, method = "hommel", n = 60))
write_ref("padj_BH_n60", p.adjust(p, method = "BH", n = 60))
