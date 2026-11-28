# catchSalmon and catchRSEM on small Salmon and RSEM outputs written here
# (data/transcripts/files/), read by both R and the Julia tests.
#
# edgeR reads the tables with readr, which is not in the reference
# environment (it has many compiled dependencies): a stand-in with readr's
# read_tsv(file, col_types) interface, on top of read.delim, is installed in
# a temporary library for this script only. jsonlite is the real one.
#
# SPDX-License-Identifier: GPL-2.0-or-later

shim <- file.path(tempdir(), "readr")
dir.create(file.path(shim, "R"), recursive = TRUE)
writeLines(c("Package: readr", "Version: 0.0.0.9000", "Title: Stand-in for read_tsv",
	"Description: Test stand-in.", "License: GPL-2"), file.path(shim, "DESCRIPTION"))
writeLines("export(read_tsv)", file.path(shim, "NAMESPACE"))
writeLines(c(
	"read_tsv <- function(file, col_types, progress = FALSE) {",
	"	x <- read.delim(file, colClasses = 'character', check.names = FALSE)",
	"	types <- strsplit(col_types, '')[[1]]",
	"	types <- c(types, rep('_', max(0, ncol(x) - length(types))))[seq_len(ncol(x))]",
	"	x <- x[, types != '_', drop = FALSE]",
	"	for(k in which(types[types != '_'] == 'd')) x[[k]] <- as.numeric(x[[k]])",
	"	x",
	"}"), file.path(shim, "R", "read_tsv.R"))
lib <- file.path(tempdir(), "lib")
dir.create(lib)
install.packages(shim, repos = NULL, type = "source", lib = lib, quiet = TRUE)
oldpaths <- .libPaths()
.libPaths(c(lib, oldpaths))

dir <- file.path(.ref$dir, "files")
dir.create(dir)
set.seed(17)

write_salmon <- function(path, names, len, efflen, reads, boot, type) {
	dir.create(file.path(path, "aux_info", "bootstrap"), recursive = TRUE)
	write.table(data.frame(Name = names, Length = len, EffectiveLength = efflen, TPM = round(reads / efflen * 1e3, 4),
		NumReads = reads), file.path(path, "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
	writeLines(sprintf('{\n    "salmon_version": "1.10.3",\n    "samp_type": "%s",\n    "num_bootstraps": %d,\n    "num_targets": %d,\n    "num_processed": 1000000\n}',
		type, ncol(boot), length(names)), file.path(path, "aux_info", "meta_info.json"))
	if(ncol(boot) > 0) {
		con <- gzcon(file(file.path(path, "aux_info", "bootstrap", "bootstraps.gz"), "wb"))
		writeBin(as.double(boot), con)
		close(con)
	}
}

# Set 1: GENCODE names, bootstrap and Gibbs samples, a transcript with no
# reads (zero bootstrap means), an effective length equal to the length
names <- c(
	"ENST00000456328.2|ENSG00000290825.1|-|-|DDX11L2-202|DDX11L2|1657|lncRNA|",
	"ENST00000450305.2|ENSG00000223972.6|OTTHUMG00000000961.2|OTTHUMT00000002844.2|DDX11L1-201|DDX11L1|632|transcribed_unprocessed_pseudogene|",
	"ENST00000488147.2|ENSG00000227232.5|OTTHUMG00000000958.1|OTTHUMT00000002839.1|WASH7P-201|WASH7P|1351|unprocessed_pseudogene|",
	"ENST00000619216.1|ENSG00000278267.1|-|-|MIR6859-1-201|MIR6859-1|68|miRNA|",
	"ENST00000473358.1|ENSG00000243485.5|OTTHUMG00000000959.2|OTTHUMT00000002840.1|MIR1302-2HG-202|MIR1302-2HG|712|lncRNA|",
	"ENST00000469289.1|ENSG00000243485.5|OTTHUMG00000000959.2|OTTHUMT00000002841.2|MIR1302-2HG-201|MIR1302-2HG|535|lncRNA|")
len <- c(1657, 632, 1351, 68, 712, 535)
nboot <- c(20, 20, 15)
for(j in 1:3) {
	efflen <- round(len - runif(6, 50, 150) + 150 * (len < 200), 3)
	if(j == 2) efflen[4] <- len[4]                                 # to be imputed
	reads <- round(rgamma(6, 2, 0.01) * c(1, 1, 1, 1, 0, 1), 3)
	boot <- matrix(rpois(6 * nboot[j], rep(reads, nboot[j]) * runif(6 * nboot[j], 0.6, 1.4)), 6, nboot[j])
	boot[5, ] <- 0
	write_salmon(file.path(dir, "salmon1", paste0("s", j)), names, len, efflen, reads, boot,
		c("bootstrap", "bootstrap", "gibbs")[j])
}
# Set 2: plain names and no resampling
for(j in 1:2)
	write_salmon(file.path(dir, "salmon2", paste0("p", j)), paste0("tx", 1:4), c(900, 1500, 300, 2200),
		c(750.5, 1320.2, 160.75, 2030), round(runif(4, 10, 500), 2), matrix(0, 4, 0), "bootstrap")

put_tx <- function(name, y) {
	write_ref(paste0(name, "_counts"), unname(y$counts))
	write_ref(paste0(name, "_rownames"), rownames(y))
	write_ref(paste0(name, "_colnames"), colnames(y))
	g <- y$genes
	rownames(g) <- NULL
	write_ref(paste0(name, "_genes"), g)
	if(!is.null(y$offset.prior)) write_ref(paste0(name, "_offset_prior"), unname(y$offset.prior))
	write_ref(paste0(name, "_prior"), y$overdispersion.prior)
	write_ref(paste0(name, "_type"), y$resample.type)
	write_ref(paste0(name, "_efflen"), unname(y$other$effective.length))
}
put_tx("salmon1", catchSalmon(sample.dirs = file.path(dir, "salmon1", c("s1", "s2", "s3")), verbose = FALSE))
put_tx("salmon1_keep", catchSalmon(sample.dirs = file.path(dir, "salmon1", c("s1", "s2", "s3")), remove.version = FALSE,
	impute.eff.len = FALSE, divide = FALSE, verbose = FALSE))
put_tx("salmon2", suppressMessages(catchSalmon(parent.dir = file.path(dir, "salmon2"), verbose = FALSE)))
l <- catchSalmon(sample.dirs = file.path(dir, "salmon1", c("s1", "s2")), DGEList = FALSE, offset.prior = FALSE, verbose = FALSE)
write_ref("salmon_list_counts", unname(l$counts))
write_ref("salmon_list_prior", l$overdispersion.prior)

# RSEM: isoforms.results with Gibbs posterior means and SDs; one effective
# length of zero
rsem <- file.path(dir, "rsem")
dir.create(rsem)
for(nm in c("ctl1", "trt1")) {
	n <- 5
	ec <- round(rgamma(n, 2, 0.02), 2)
	pm <- ec * runif(n, 0.9, 1.1)
	el <- round(c(900, 1500, 300, 2200, 50) - runif(n, 0, 30), 2)
	if(nm == "trt1") el[5] <- 0
	d <- data.frame(transcript_id = paste0("T", 1:n), gene_id = paste0("G", c(1, 1, 2, 3, 3)),
		length = c(900, 1500, 300, 2200, 50), effective_length = el, expected_count = ec,
		TPM = 1, FPKM = 1, IsoPct = 20, posterior_mean_count = round(pm, 2),
		posterior_standard_deviation_of_count = round(sqrt(pm) * runif(n, 0.8, 2), 2),
		pme_TPM = 1, pme_FPKM = 1, IsoPct_from_pme_TPM = 20)
	write.table(d, file.path(rsem, paste0(nm, ".isoforms.results")), sep = "\t", quote = FALSE, row.names = FALSE)
}
put_tx("rsem", catchRSEM(parent.dir = rsem, verbose = FALSE))
put_tx("rsem_ngibbs", catchRSEM(parent.dir = rsem, ngibbs = c(50, 200), verbose = FALSE))

# Two concatenated gzip members, for the Julia reader
two <- file.path(dir, "two_members.gz")
for(part in c("abc", "def")) {
	tmp <- tempfile()
	con <- gzfile(tmp, "wb")
	writeChar(part, con, eos = NULL)
	close(con)
	file.append(two, tmp)
}

.libPaths(oldpaths)
