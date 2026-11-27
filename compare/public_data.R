#!/usr/bin/env Rscript
# Download public RNA-seq data sets and write them as compare/run.sh input
# (compare/public/<name>/counts.tsv and samples.tsv). Needs only base R and
# an internet connection; nothing is installed.
#
#   Rscript compare/public_data.R
#
# - pasilla: Drosophila S2 cells, pasilla knock-down against control, 7
#   libraries, single-end and paired-end (Brooks et al. 2011; Bioconductor
#   data package pasilla). Design ~ type + condition.
# - GSE60450: mouse mammary gland, basal and luminal cells from virgin,
#   pregnant and lactating mice, 12 libraries (Fu et al. 2015; the data of
#   the edgeR workflow "From reads to genes to pathways"). Design
#   ~ celltype + stage.
# - pickrell: lymphoblastoid cell lines of 69 Yoruba individuals (Pickrell
#   et al. 2010; Bioconductor data package tweeDEseqCountData). Design
#   ~ sex.
# - montgomery_cheung: lymphoblastoid cell lines of CEU individuals from two
#   studies, 60 + 41 libraries (Montgomery et al. 2010, Cheung et al. 2010;
#   tweeDEseqCountData). Design ~ study + sex.
#
# SPDX-License-Identifier: GPL-2.0-or-later

args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", grep("^--file=", args, value = TRUE))))
root <- file.path(here, "public")
dl <- file.path(root, "downloads")
dir.create(dl, recursive = TRUE, showWarnings = FALSE)

bioc <- "https://bioconductor.org/packages/3.24/data/experiment/src/contrib"
geo <- "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE60450&format=file&file=GSE60450_Lactation-GenewiseCounts.txt.gz"
files <- c(
	pasilla = file.path(bioc, "pasilla_1.42.0.tar.gz"),
	tweeDEseqCountData = file.path(bioc, "tweeDEseqCountData_1.52.0.tar.gz"),
	GSE60450 = geo)
dest <- file.path(dl, c("pasilla_1.42.0.tar.gz", "tweeDEseqCountData_1.52.0.tar.gz", "GSE60450_Lactation-GenewiseCounts.txt.gz"))
options(timeout = 600)
for(i in seq_along(files))
	if(!file.exists(dest[i])) download.file(files[i], dest[i], mode = "wb", quiet = TRUE)

write_set <- function(name, counts, samples) {
	out <- file.path(root, name)
	dir.create(out, showWarnings = FALSE)
	storage.mode(counts) <- "integer"
	write.table(data.frame(GeneID = rownames(counts), counts, check.names = FALSE), file.path(out, "counts.tsv"),
		sep = "\t", quote = FALSE, row.names = FALSE)
	write.table(samples, file.path(out, "samples.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
	cat(sprintf("%-18s %6d genes x %3d libraries\n", name, nrow(counts), ncol(counts)))
}

# pasilla: the count table and sample annotation in inst/extdata
ex <- file.path(dl, "pasilla_extdata")
untar(dest[1], files = c("pasilla/inst/extdata/pasilla_gene_counts.tsv", "pasilla/inst/extdata/pasilla_sample_annotation.csv"),
	exdir = ex)
x <- read.delim(file.path(ex, "pasilla/inst/extdata/pasilla_gene_counts.tsv"), row.names = 1, check.names = FALSE)
a <- read.csv(file.path(ex, "pasilla/inst/extdata/pasilla_sample_annotation.csv"))
a$sample <- sub("fb$", "", a$file)
a <- a[match(colnames(x), a$sample), ]
write_set("pasilla", as.matrix(x), data.frame(sample = a$sample, type = a$type, group = a$condition))

# GSE60450: the gene-wise counts from GEO; MCL1-L* luminal and MCL1-D*
# basal cells, two mice per stage (GEO series matrix)
x <- read.delim(dest[3], row.names = 1, check.names = FALSE)
x <- as.matrix(x[, -1])                                  # drop Length
id <- substr(colnames(x), 1, 7)
stage <- c(G = "virgin", H = "virgin", I = "pregnant", J = "pregnant", K = "lactating", L = "lactating",
           A = "virgin", B = "virgin", C = "pregnant", D = "pregnant", E = "lactating", F = "lactating")
colnames(x) <- id
write_set("GSE60450", x, data.frame(sample = id, celltype = ifelse(substr(id, 6, 6) == "L", "luminal", "basal"),
	group = stage[substr(id, 7, 7)]))

# tweeDEseqCountData: ExpressionSets, read without Biobase through their slots
ex <- file.path(dl, "twee_data")
untar(dest[2], files = paste0("tweeDEseqCountData/data/", c("pickrell1", "montgomery", "cheung"), ".rda"), exdir = ex)
eset <- function(name) {
	e <- new.env()
	load(file.path(ex, "tweeDEseqCountData/data", paste0(name, ".rda")), envir = e)
	x <- get(ls(e)[1], e)
	list(counts = get("exprs", envir = attr(x, "assayData")), pheno = attr(attr(x, "phenoData"), "data"))
}
p <- eset("pickrell1")
write_set("pickrell", p$counts, data.frame(sample = colnames(p$counts), group = as.character(p$pheno$gender)))
m <- eset("montgomery")
ch <- eset("cheung")
stopifnot(identical(rownames(m$counts), rownames(ch$counts)))
counts <- cbind(as.matrix(m$counts), as.matrix(ch$counts))
colnames(counts) <- make.unique(colnames(counts))     # some individuals are in both studies
write_set("montgomery_cheung", counts, data.frame(sample = colnames(counts),
	study = c(rep("Montgomery", ncol(m$counts)), rep("Cheung", ncol(ch$counts))),
	group = as.character(c(m$pheno$gender, ch$pheno$gender))))
