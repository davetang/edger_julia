# Data sets shared by the reference cases. Each function sets its own seed,
# so every case that calls it gets identical data. Sourced by make_refs.R.
#
# SPDX-License-Identifier: GPL-2.0-or-later

sim_data <- function()
# Negative binomial counts: 200 genes x 6 libraries in two groups, 20 genes up
# 4-fold in group B, BCV 0.3 (dispersion 0.09). Awkward rows on purpose:
# genes 50-51 all zero, gene 52 absent from group B, gene 53 dominating
# every library.
{
	set.seed(20261127)
	ngenes <- 200L
	group <- factor(rep(c("A", "B"), each = 3L))
	lib_size <- round(runif(6L, 0.6e6, 1.4e6))
	abundance <- rgamma(ngenes, shape = 0.6, rate = 0.6) / ngenes
	fold <- rep(1, ngenes)
	fold[1:20] <- 4
	mu <- outer(abundance, lib_size) * cbind(1, 1, 1, fold, fold, fold)
	counts <- matrix(rnbinom(ngenes * 6L, mu = mu, size = 1 / 0.09), ngenes, 6L)
	counts[c(50L, 51L), ] <- 0L
	counts[52L, 4:6] <- 0L
	counts[53L, ] <- counts[53L, ] + 500000L
	storage.mode(counts) <- "integer"
	list(counts = counts, group = group)
}

sparse_data <- function()
# Low counts with many zeros and ties, as in single-cell or shallow data:
# 300 genes x 8 libraries in two groups of 4, library sizes varying 4-fold,
# 30 genes up 3-fold in "trt". Even-numbered genes are zero in library 1.
{
	set.seed(1103)
	ngenes <- 300L
	group <- factor(rep(c("ctl", "trt"), each = 4L))
	lib_scale <- c(0.5, 1, 1.5, 2, 0.6, 1.1, 1.4, 1.9)
	abundance <- rgamma(ngenes, shape = 0.4, rate = 0.2)
	mu <- outer(abundance, lib_scale)
	mu[1:30, 5:8] <- mu[1:30, 5:8] * 3
	counts <- matrix(rnbinom(ngenes * 8L, mu = mu, size = 2), ngenes, 8L)
	counts[, 1] <- pmin(counts[, 1], ifelse(seq_len(ngenes) %% 2L == 0L, 0L, counts[, 1]))
	storage.mode(counts) <- "integer"
	list(counts = counts, group = group)
}
