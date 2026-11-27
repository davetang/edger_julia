#!/usr/bin/env Rscript
# Regenerate the reference outputs in test/reference/data/ from edgeR.
#
#   micromamba run -n edger-ref Rscript test/reference/make_refs.R [case ...]
#
# With no arguments every script in test/reference/cases/ is run. Each case
# script runs in a fresh environment with the default RNG, after its output
# directory is emptied, so regenerating is deterministic: a run against the
# same R and edgeR versions should leave `git diff` clean.
#
# SPDX-License-Identifier: GPL-2.0-or-later

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
cases_dir <- file.path(here, "cases")
data_dir <- file.path(here, "data")
source(file.path(here, "helpers.R"))
source(file.path(here, "datasets.R"))

suppressPackageStartupMessages(library(edgeR))
if(packageVersion("edgeR") != "5.0.0")
	stop("expected edgeR 5.0.0, found ", packageVersion("edgeR"), "; run ./setup.sh r")

cases <- commandArgs(trailingOnly = TRUE)
if(!length(cases)) cases <- sub("\\.R$", "", list.files(cases_dir, pattern = "\\.R$"))

for(case in cases) {
	script <- file.path(cases_dir, paste0(case, ".R"))
	if(!file.exists(script)) stop("no such case: ", script)
	unlink(file.path(data_dir, case), recursive = TRUE)
	ref_case(case, data_dir)
	RNGkind("Mersenne-Twister", "Inversion", "Rejection")
	sys.source(script, envir = new.env(parent = globalenv()))
	cat(sprintf("%-20s %d files\n", case, length(list.files(file.path(data_dir, case)))))
}

# Versions the references were made with; paths are left out on purpose.
manifest <- c(
	r = paste(R.version$major, R.version$minor, sep = "."),
	edgeR = format(packageVersion("edgeR")),
	limma = format(packageVersion("limma")),
	statmod = format(packageVersion("statmod")),
	bioconductor = "3.24",
	lapack = La_version(),
	blas = basename(extSoftVersion()[["BLAS"]]))
writeLines(
	c("# Written by test/reference/make_refs.R; do not edit.",
	  sprintf('%s = "%s"', names(manifest), manifest)),
	file.path(data_dir, "manifest.toml"))
