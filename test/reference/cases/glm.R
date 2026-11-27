# Phase 2: negative binomial GLM fitting (glmFit, mglmOneWay,
# mglmLevenberg, predFC).
#
# SPDX-License-Identifier: GPL-2.0-or-later

fit_refs <- function(prefix, fit) {
	write_ref(paste0(prefix, "_coefficients"), unname(fit$coefficients))
	if(!is.null(fit$unshrunk.coefficients))
		write_ref(paste0(prefix, "_unshrunk"), unname(fit$unshrunk.coefficients))
	write_ref(paste0(prefix, "_fitted"), unname(fit$fitted.values))
	if(!is.null(fit$deviance)) write_ref(paste0(prefix, "_deviance"), fit$deviance)
	if(!is.null(fit$iter)) write_ref(paste0(prefix, "_iter"), fit$iter)
	if(!is.null(fit$failed)) write_ref(paste0(prefix, "_failed"), fit$failed)
	if(!is.null(fit$method)) write_ref(paste0(prefix, "_method"), fit$method)
}

d <- sim_data()
counts <- d$counts
nr <- nrow(counts)
write_ref("counts", counts)
write_ref("group", d$group)

# DGEList path: default ~group design (one-way), common dispersion
y <- normLibSizes(DGEList(counts, group = d$group))
y$common.dispersion <- 0.09
write_ref("norm_factors", y$samples$norm.factors)
fit <- glmFit(y)
fit_refs("dge", fit)
write_ref("dge_coef_names", colnames(fit$design))
write_ref("dge_df_residual", fit$df.residual)
write_ref("dge_AveLogCPM", fit$AveLogCPM)

# A general design (Levenberg), tagwise dispersions, no shrinkage
cov <- c(1.2, 0.3, -0.5, 0.8, -1.1, 0.4)
design <- unname(cbind(1, as.integer(d$group == "B"), cov))
set.seed(11)
tagwise <- 0.09 * exp(rnorm(nr, sd = 0.5))
write_ref("design", design)
write_ref("tagwise", tagwise)
fit_refs("lev", glmFit(counts, design, dispersion = tagwise, prior.count = 0))
fit_refs("lev_shrunk", glmFit(counts, design, dispersion = tagwise))

# Weights, a matrix offset, a dispersion matrix and starting values
set.seed(12)
weights <- matrix(runif(nr * 6, 0.5, 2), nr, 6)
offset <- matrix(log(colSums(counts)), nr, 6, byrow = TRUE) + matrix(rnorm(nr * 6, sd = 0.05), nr, 6)
dispmat <- matrix(tagwise, nr, 6) * matrix(runif(nr * 6, 0.8, 1.2), nr, 6)
write_ref("weights", weights)
write_ref("offset", offset)
write_ref("dispmat", dispmat)
fit_refs("lev_weighted", glmFit(counts, design, dispersion = dispmat, offset = offset, weights = weights))
fit_refs("oneway_weighted", glmFit(counts, model.matrix(~d$group), dispersion = tagwise, offset = offset, weights = weights))
start <- cbind(rep(-8, nr), 0.1, -0.05)
write_ref("start", start)
fit_refs("lev_start", glmFit(counts, design, dispersion = tagwise, start = start, prior.count = 0))

# Three groups: a one-way layout with a non-indicator design (dgesv back-transform)
s <- sparse_data()
group3 <- factor(c("a", "a", "a", "b", "b", "c", "c", "c"))
design3 <- unname(model.matrix(~group3))
write_ref("sparse_counts", s$counts)
write_ref("group3", group3)
write_ref("design3", design3)
fit_refs("three", glmFit(s$counts, design3, dispersion = 0.2))

# mglmLevenberg: both starting methods; weights repeated per sample (one QR)
# and per gene (a QR per gene)
fit_refs("ml_null", mglmLevenberg(counts, design, dispersion = tagwise, offset = log(colSums(counts))))
fit_refs("ml_y", mglmLevenberg(counts, design, dispersion = tagwise, offset = log(colSums(counts)), start.method = "y"))
wvec <- c(1, 2, 0.5, 1, 1.5, 1)
write_ref("wvec", wvec)
fit_refs("ml_y_wvec", mglmLevenberg(counts, design, dispersion = 0.1, offset = log(colSums(counts)), weights = wvec, start.method = "y"))
fit_refs("ml_y_wmat", mglmLevenberg(counts, design, dispersion = 0.1, offset = log(colSums(counts)), weights = weights, start.method = "y"))
fit_refs("ml_empty", mglmLevenberg(counts, design[, 0, drop = FALSE], dispersion = 0.1, offset = log(colSums(counts))))

# mglmOneWay: by group, by a non-indicator design, designAsFactor
fit_refs("mow_group", mglmOneWay(s$counts, group = group3, dispersion = 0.2, offset = log(colSums(s$counts))))
fit_refs("mow_design", mglmOneWay(s$counts, design = design3, dispersion = 0.2, offset = log(colSums(s$counts))))
write_ref("design_as_factor", as.integer(designAsFactor(design3)))
write_ref("design_as_factor_cov", as.integer(designAsFactor(cbind(1, round(cov)))))

# predFC
write_ref("predfc", unname(predFC(counts, design, prior.count = 2, dispersion = 0.1)))
