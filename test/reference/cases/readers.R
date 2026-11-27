# Phase 6d: limma's removeExt, readDGE, and featureCounts2DGEList on
# featureCounts' text output. The input files are written here, into
# data/readers/files/, and read by both R and the Julia tests. For
# featureCounts2DGEList the text output is parsed into the list that
# Rsubread's featureCounts() returns.
#
# SPDX-License-Identifier: GPL-2.0-or-later

dir <- file.path(.ref$dir, "files")
dir.create(dir)

# --- removeExt
rx <- list(
	c("a.txt", "b.txt"), c("a.txt", "b.csv"), c("s1.sorted.bam", "s2.sorted.bam"),
	c("abc", "def"), c("x", "x"), c("bam", "s1.bam"), c("a.b.c", "d.e.c"), c("", "a.txt"))
for(k in seq_along(rx)) {
	write_ref(sprintf("rx_in_%d", k), rx[[k]])
	write_ref(sprintf("rx_out_%d", k), limma::removeExt(rx[[k]]))
}
write_ref("rx_sep", limma::removeExt(c("a_1", "b_1"), sep = "_"))

put_dge <- function(name, y) {
	write_ref(paste0(name, "_counts"), unname(y$counts))
	write_ref(paste0(name, "_rownames"), rownames(y))
	write_ref(paste0(name, "_colnames"), colnames(y))
	write_ref(paste0(name, "_lib_size"), y$samples$lib.size)
	write_ref(paste0(name, "_group"), as.character(y$samples$group))
	if(!is.null(y$genes)) write_ref(paste0(name, "_genes"), data.frame(y$genes, row.names = NULL))
	if(!is.null(y$samples$PropAssigned)) write_ref(paste0(name, "_prop"), y$samples$PropAssigned)
}

# --- readDGE: htseq-count style files (no header), tags in different orders
# and partly different between files, htseq's summary lines at the end
set.seed(5)
tags <- c(sprintf("ENSG%05d", c(3, 1, 7, 12, 5, 9, 2, 20)), "__no_feature", "__ambiguous")
keep <- list(1:10, c(2, 1, 4, 3, 5:8, 9, 10), c(7, 5, 3, 1, 8, 4, 9, 10))
htseq <- c("s1.counts", "s2.counts", "s3.counts")
for(k in 1:3) {
	t <- tags[keep[[k]]]
	if(k == 3) t <- c(t[1:6], "ENSG00030", t[7:8])
	write.table(data.frame(t, rpois(length(t), 50)), file.path(dir, htseq[k]),
		sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
put_dge("htseq", suppressMessages(readDGE(htseq, path = dir, header = FALSE, group = c("A", "B", "B"))))

# Files with a header and the counts in column 3; a data frame of targets
for(k in 1:2) {
	n <- 6L
	d <- data.frame(id = paste0("t", sample(n)), length = sample(100:200, n), count = rpois(n, 20))
	write.table(d, file.path(dir, sprintf("lib%d.tsv", k)), sep = "\t", quote = FALSE, row.names = FALSE)
}
targets <- data.frame(files = c("lib1.tsv", "lib2.tsv"), group = c("ctl", "trt"), batch = c(1, 2))
put_dge("targets", readDGE(targets, path = dir, columns = c(1, 3), labels = c("L1", "L2")))
put_dge("named", readDGE(c("lib1.tsv", "lib2.tsv"), path = dir, columns = c("id", "count")))

# --- featureCounts output
header <- function(file, samples)
	sprintf('# Program:featureCounts v2.0.6; Command:"featureCounts" "-a" "genes.gtf" "-o" "%s" %s',
		file, paste0('"', samples, '"', collapse = " "))
write_fc <- function(file, ann, counts, stat) {
	lines <- c(header(file, colnames(counts)),
		paste(c(names(ann), colnames(counts)), collapse = "\t"),
		do.call(paste, c(ann, as.data.frame(counts), sep = "\t")))
	writeLines(lines, file.path(dir, file))
	if(!is.null(stat)) {
		s <- cbind(data.frame(Status = rownames(stat)), as.data.frame(stat, optional = TRUE))
		write.table(s, file.path(dir, paste0(file, ".summary")), sep = "\t", quote = FALSE, row.names = FALSE)
	}
}
make_stat <- function(counts) {
	stat <- rbind(Assigned = colSums(counts), Unassigned_Unmapped = rpois(ncol(counts), 30),
		Unassigned_NoFeatures = rpois(ncol(counts), 60), Unassigned_Ambiguity = rpois(ncol(counts), 5))
	colnames(stat) <- colnames(counts)
	stat
}
# Rsubread's featureCounts() result from the text output
read_fc <- function(file, nsamples) {
	x <- read.delim(file.path(dir, file), comment.char = "#", check.names = FALSE, stringsAsFactors = FALSE)
	nc <- ncol(x)
	ann <- x[, 1:(nc - nsamples)]
	names(ann)[1] <- "GeneID"
	counts <- as.matrix(x[, (nc - nsamples + 1):nc])
	rownames(counts) <- ann$GeneID
	stat <- read.delim(file.path(dir, paste0(file, ".summary")), check.names = FALSE, stringsAsFactors = FALSE)
	list(counts = counts, annotation = ann, targets = colnames(counts), stat = stat)
}

# Gene level (meta-features): one gene spans two chromosomes
bam <- c("aln/s1.sorted.bam", "aln/s2.sorted.bam", "aln/s3.sorted.bam")
ann <- data.frame(
	Geneid = c("G1", "G2", "G3", "G4", "G5"),
	Chr = c("chr1;chr1;chr1", "chr1", "chr2;chr2", "chr1;chr2", "chr10"),
	Start = c("100;300;500", "1000", "50;80", "2000;10", "7"),
	End = c("200;400;650", "1500", "70;120", "2100;40", "90"),
	Strand = c("+;+;+", "-", "-;-", "+;+", "+"),
	Length = c(353L, 501L, 62L, 133L, 84L))
counts <- matrix(rpois(15, 30), 5, 3, dimnames = list(NULL, bam))
counts[2, 1] <- 0L
write_fc("fc_gene.txt", ann, counts, make_stat(counts))
put_dge("fc_gene", featureCounts2DGEList(read_fc("fc_gene.txt", 3), verbose = FALSE))

# Simple features (single regions with unique IDs)
ann <- data.frame(Geneid = paste0("r", 1:4), Chr = c("chr2", "chr1", "chr1", "chrX"),
	Start = c(10L, 500L, 20L, 5L), End = c(60L, 800L, 90L, 50L), Strand = c("+", "-", "+", "+"),
	Length = c(51L, 301L, 71L, 46L))
counts <- matrix(rpois(8, 10), 4, 2, dimnames = list(NULL, c("a.bam", "b.bam")))
write_fc("fc_simple.txt", ann, counts, make_stat(counts))
put_dge("fc_simple", featureCounts2DGEList(read_fc("fc_simple.txt", 2), verbose = FALSE))

# Feature level (-f, exons): gene IDs repeat, rows out of genomic order, an
# exon of G5 starts where one of G1 does, and an extra attribute column
ann <- data.frame(
	Geneid = c("G2", "G1", "G1", "G1", "G3", "G3", "G4", "G5", "G5"),
	Chr = c("chr1", "chr1", "chr1", "chr1", "chr10", "chr10", "chr2", "chr1", "chr1"),
	Start = c(1000L, 500L, 100L, 300L, 80L, 50L, 10L, 500L, 900L),
	End = c(1500L, 650L, 200L, 400L, 120L, 70L, 20L, 520L, 950L),
	Strand = c("-", "+", "+", "+", "-", "-", "+", "-", "-"),
	Length = c(501L, 151L, 101L, 101L, 41L, 21L, 11L, 21L, 51L),
	gene_name = c("Beta", "Alpha", "Alpha", "Alpha", "Gamma", "Gamma", "Delta", "Eps", "Eps"))
counts <- matrix(rpois(18, 25), 9, 2, dimnames = list(NULL, c("x1.bam", "x2.bam")))
write_fc("fc_exon.txt", ann, counts, make_stat(counts))
put_dge("fc_exon", featureCounts2DGEList(read_fc("fc_exon.txt", 2), verbose = FALSE))
