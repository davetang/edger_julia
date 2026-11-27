# Phase 0: prove the R -> Julia round trip.
#
# 1. format_*: values chosen to break a sloppy writer or reader (denormals,
#    signed zero, NA vs NaN, Inf, strings that look like numbers).
# 2. sim_*: a small simulated count data set that later phases reuse, with
#    awkward rows on purpose (all-zero genes, a single huge gene).
#
# SPDX-License-Identifier: GPL-2.0-or-later

write_ref("format_doubles", c(1/3, 0.1, -2.5e-300, 5e-324, 2.2250738585072014e-308,
	1.7976931348623157e308, -0.0, Inf, -Inf, NaN, NA, 123456789012345678))
write_ref("format_integers", c(0L, -7L, .Machine$integer.max, NA))
write_ref("format_logicals", c(TRUE, FALSE, NA))
write_ref("format_strings", c("gene_1", "", "NA_not_missing", "3.14", NA, "TRUE"))
write_ref("format_empty", numeric(0))
write_ref("format_matrix", matrix(c(1.5, NA, NaN, -Inf, 0, 1e-10), 2, 3))
write_ref("format_table", data.frame(
	row.names = c("g1", "g2", "g3"),
	logFC = c(1.25, -0.5, NA),
	PValue = c(1e-12, 0.5, 1),
	group = factor(c("A", "B", "A")),
	keep = c(TRUE, FALSE, NA),
	count = c(10L, 0L, NA)))

# The shared simulated data set (datasets.R).
d <- sim_data()
write_ref("sim_counts", d$counts)
write_ref("sim_group", d$group)
write_ref("sim_lib_size", colSums(d$counts))
