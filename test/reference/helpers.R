# Helpers for writing the reference outputs that the Julia tests read
# (test/reftools.jl is the reader). Sourced by make_refs.R.
#
# Each reference is one text file, data/<case>/<name>.tsv. Line 1 describes it:
#
#   # kind=vector type=<type> length=<n>          then one value per line
#   # kind=matrix type=<type> dim=<nrow>,<ncol>   then one row per line, tab-separated
#   # kind=table types=<t1>,<t2>,... nrow=<n>     then a header of column names,
#                                                 then one row per line, tab-separated
#
# <type> is double, integer, logical or character. Doubles are written with 17
# significant digits, which round-trips every double exactly. NA is written as
# "NA" and NaN as "NaN", so the reader can keep them apart. Names (dimnames,
# vector names) are dropped; write them as their own reference when a test
# needs them. A data frame's non-automatic row names become a first column
# called "rownames".
#
# SPDX-License-Identifier: GPL-2.0-or-later

.ref <- new.env()

ref_case <- function(case, root)
# Direct the following write_ref() calls to data/<case>/
{
	.ref$dir <- file.path(root, case)
	dir.create(.ref$dir, recursive = TRUE, showWarnings = FALSE)
	invisible(.ref$dir)
}

ref_type <- function(x)
{
	if(is.factor(x)) return("character")
	type <- typeof(x)
	if(!type %in% c("double", "integer", "logical", "character"))
		stop("unsupported type for a reference: ", type)
	type
}

ref_format <- function(x)
# Format an atomic vector as strings, one per element
{
	if(is.factor(x)) x <- as.character(x)
	out <- switch(typeof(x),
		double = sprintf("%.17g", x),
		integer = as.character(x),
		logical = ifelse(x, "TRUE", "FALSE"),
		character = {
			if(any(grepl("[\t\n\r]", x)))
				stop("character references cannot contain tabs or newlines")
			x
		})
	out[is.na(x) & !is.nan(x)] <- "NA"
	out
}

write_ref <- function(name, x)
# Write x (atomic vector, factor, matrix or data frame) to data/<case>/<name>.tsv
{
	if(is.null(.ref$dir)) stop("call ref_case() first")
	if(is.data.frame(x)) {
		if(.row_names_info(x) > 0L)
			x <- cbind(data.frame(rownames = rownames(x)), x)
		types <- vapply(x, ref_type, "")
		cols <- lapply(x, ref_format)
		body <- if(nrow(x)) do.call(paste, c(cols, sep = "\t")) else character(0)
		lines <- c(
			sprintf("# kind=table types=%s nrow=%d", paste(types, collapse = ","), nrow(x)),
			paste(names(x), collapse = "\t"),
			body)
	} else if(is.matrix(x)) {
		cells <- matrix(ref_format(as.vector(x)), nrow(x), ncol(x))
		body <- if(nrow(x)) apply(cells, 1L, paste, collapse = "\t") else character(0)
		lines <- c(
			sprintf("# kind=matrix type=%s dim=%d,%d", ref_type(x), nrow(x), ncol(x)),
			body)
	} else if(is.atomic(x) && is.null(dim(x))) {
		lines <- c(
			sprintf("# kind=vector type=%s length=%d", ref_type(x), length(x)),
			ref_format(x))
	} else {
		stop("cannot write a reference of class ", class(x)[1])
	}
	writeLines(lines, file.path(.ref$dir, paste0(name, ".tsv")), useBytes = TRUE)
	invisible(x)
}
