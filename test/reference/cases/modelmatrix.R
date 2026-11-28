# R's model.matrix for the formulas edgeR designs use, for model_matrix:
# factors (character columns) with treatment contrasts, numeric covariates,
# no intercept, interactions, nested terms, factor() and logical columns.
#
# SPDX-License-Identifier: GPL-2.0-or-later

d <- data.frame(
	group = c("A", "A", "B", "B", "C", "C", "A", "B"),
	batch = c("b1", "b2", "b1", "b2", "b1", "b2", "b2", "b1"),
	sex = c("F", "M", "M", "F", "F", "M", "F", "M"),
	x = c(0.5, 1.2, -0.3, 2.0, 0.8, 1.5, -1.1, 0.0),
	num = c(1, 2, 3, 1, 2, 3, 1, 2),
	flag = c(TRUE, FALSE, TRUE, TRUE, FALSE, FALSE, TRUE, FALSE),
	stringsAsFactors = FALSE)
d$`my var` <- c("u", "v", "u", "v", "v", "u", "u", "v")       # not a syntactic name
write_ref("data", d)

formulas <- c(
	"~group", "~0 + group", "~group - 1", "~1 + group", "~ 1",
	"~group + batch", "~0 + group + batch", "~batch + group",
	"~group * batch", "~group:batch", "~0 + group:batch", "~group + group:batch",
	"~group + batch + group:batch", "~batch:group + group", "~group * batch * sex",
	"~sex + group:batch", "~x", "~0 + x", "~group + x", "~group * x", "~group:x",
	"~0 + group + group:x", "~x:batch", "~group + x + x:batch", "~factor(num)",
	"~factor(num) + group", "~num", "~group + batch + sex", "~flag", "~group + flag",
	"y ~ group + batch", "~ `group` + batch", "~ `my var` + group", "~ group:`my var`")
write_ref("formulas", formulas)
for(k in seq_along(formulas)) {
	m <- model.matrix(as.formula(formulas[k]), data = cbind(d, y = 1))
	write_ref(sprintf("mm_%02d", k), unname(m))
	write_ref(sprintf("mm_%02d_names", k), colnames(m))
}
