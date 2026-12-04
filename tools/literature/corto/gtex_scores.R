#!/usr/bin/env Rscript
# Reconstruct P117's transformed counts, TPM and scores from the deposited adrenal tissue series.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
work <- normalizePath(args[1])
authors <- normalizePath(args[2])
original <- file.path(work, "originals")
suppressPackageStartupMessages({
    library(SummarizedExperiment)
    library(data.table)
})
source(file.path(original, "recount3_historical_transform_counts.R"))
source(file.path(original, "recount_historical_getRPKM.R"))
source(file.path(original, "recount_historical_getTPM.R"))
gztable <- function(file, ...) {
    as.data.frame(fread(cmd = paste("gzip -dc", shQuote(file)), sep = "\t", ...))
}
get_meta <- function(tag) {
    file <- file.path(original, paste0("gtex.", tag, ".ADRENAL_GLAND.MD.gz"))
    gztable(file, header = TRUE)
}
count_table <- gztable(file.path(original, "gtex.gene_sums.ADRENAL_GLAND.G026.gz"), skip = "gene_id")
features <- count_table[[1]]
counts <- as.matrix(count_table[-1])
rownames(counts) <- features
rm(count_table)
stopifnot(nrow(counts) == 63856L, ncol(counts) == 274L, !anyDuplicated(features), !anyDuplicated(colnames(counts)))
gene_table <- read.delim(gzfile(file.path(original, "human.gene_sums.G026.gtf.gz")), header = FALSE,
                         comment.char = "#", quote = "", stringsAsFactors = FALSE)
gene_ids <- sub('.*gene_id "([^"]+)".*', "\\1", gene_table[[9]])
symbols <- sub('.*gene_name "([^"]+)".*', "\\1", gene_table[[9]])
match_rows <- match(features, gene_ids)
stopifnot(!anyNA(match_rows), !anyDuplicated(gene_ids), all(gene_table[[6]][match_rows] > 0))
gene_table <- gene_table[match_rows, ]
gr <- GRanges(gene_table[[1]], IRanges(start = gene_table[[4]], end = gene_table[[5]]),
              strand = gene_table[[7]], score = gene_table[[6]])
names(gr) <- features
sex_table <- get_meta("gtex")
qc <- get_meta("recount_qc")
seq_qc <- get_meta("recount_seq_qc")
project <- get_meta("recount_project")
samples <- colnames(counts)
stopifnot(all(vapply(list(sex_table, qc, seq_qc, project), function(x)
    !anyDuplicated(x$external_id) && setequal(samples, x$external_id), logical(1))))
sex_table <- sex_table[match(samples, sex_table$external_id), ]
qc <- qc[match(samples, qc$external_id), ]
seq_qc <- seq_qc[match(samples, seq_qc$external_id), ]
meta <- DataFrame(external_id = samples, recount_qc.bc_auc.all_reads_all_bases = qc$bc_auc.all_reads_all_bases,
                  recount_qc.star.average_mapped_length = qc$star.average_mapped_length,
                  recount_qc.star.all_mapped_reads = qc$star.all_mapped_reads,
                  recount_seq_qc.avg_len = seq_qc$avg_len, row.names = samples)
rse <- SummarizedExperiment(assays = list(raw_counts = counts), rowRanges = gr, colData = meta)
rm(counts)
assay(rse, "counts") <- transform_counts(rse)
tpm <- getTPM(rse, length_var = "score")
stopifnot(identical(rownames(tpm), features), identical(colnames(tpm), samples), all(is.finite(tpm)),
          max(abs(colSums(tpm) - 1e6)) < 1e-6)
signatures <- jsonlite::fromJSON(file.path(work, "signatures.json"))
map <- read.delim(file.path(original, "may2025.archive.ensembl.org.biomart.tsv"), header = FALSE,
                  col.names = c("ensembl_gene_id", "hgnc_symbol"))
unversioned <- sub("\\..*$", "", features)
groups <- lapply(signatures, function(symbols) features[unversioned %in% map$ensembl_gene_id[map$hgnc_symbol %in% symbols]])
stopifnot(identical(as.integer(lengths(groups)), c(26L, 18L)),
          identical(as.integer(lengths(signatures)), c(25L, 13L)))
gtf_groups <- lapply(signatures, function(s) features[symbols[match_rows] %in% s])
gmt_path <- file.path(work, "adrenal.gmt")
writeLines(vapply(names(groups), function(n) paste(c(n, "P117", groups[[n]]), collapse = "\t"), ""), gmt_path)
sex <- factor(ifelse(sex_table$SEX == 1, "Male", "Female"), levels = c("Female", "Male"))
donor_sex <- unique(data.frame(id = sex_table$SUBJID, sex = sex))
stopifnot(length(sex) == 274L, identical(as.integer(table(sex)), c(106L, 168L)), nrow(donor_sex) == 268L)
out <- gzfile(file.path(work, "gtex-adrenal-tpm.tsv.gz"), "wt", compression = 3)
writeLines(paste(c("sample_id", features), collapse = "\t"), out)
for (i in seq_len(ncol(tpm))) writeLines(paste(c(samples[i], sprintf("%.17g", tpm[, i])), collapse = "\t"), out)
close(out)
row_count <- table(sex_table$SUBJID)
constant <- rowSums(tpm != tpm[, 1]) == 0
metadata <- list(features = length(features), samples = length(samples), unique_donors = length(row_count),
    constant_zero_TPM_rows = sum(constant & tpm[, 1] == 0), constant_nonzero_TPM_rows = sum(constant & tpm[, 1] != 0),
    samples_per_donor = as.list(table(as.integer(row_count))), sample_sex = as.list(table(sex)),
    unique_donor_sex = as.list(table(donor_sex$sex)), symbols = signatures, mapped_feature_ids = groups,
    same_membership_as_GENCODE26_gene_names = identical(gtf_groups, groups),
    gene_mapping = lapply(groups, function(ids) setNames(as.list(map$hgnc_symbol[match(sub("\\..*$", "", ids), map$ensembl_gene_id)]), ids)),
    R = R.version.string, R_package_versions = as.list(sapply(c("SummarizedExperiment", "data.table", "jsonlite"),
                                                              function(n) as.character(packageVersion(n)))))
jsonlite::write_json(metadata, file.path(work, "gt-metadata.json"), auto_unbox = TRUE, pretty = TRUE)
rm(rse, gr, qc, seq_qc, project, gene_table)
invisible(gc())
script_path <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1])
source(file.path(dirname(normalizePath(script_path)), "gtex_statistics.R"))
for (ver in c("1.2.2", "1.2.4")) {
    dest <- file.path(work, paste0("R-original-", ver))
    dir.create(dest, showWarnings = FALSE)
    files <- c("corto/R/functions.R", "corto/R/gsea.R")
    utils::untar(file.path(authors, paste0("corto_", ver, ".tar.gz")), files = files, exdir = dest)
    env <- new.env(parent = globalenv())
    for (n in files) sys.source(file.path(dest, n), envir = env)
    scores <- env$ssgsea(inmat = tpm, groups = groups, minsize = 2)
    # corto's row scaling drops sample dimension names. The original notebook restores them in matrix order.
    stopifnot(identical(dim(scores), c(2L, 274L)), identical(rownames(scores), names(groups)),
              is.null(colnames(scores)) || identical(colnames(scores), samples))
    colnames(scores) <- samples
    table_out <- data.frame(sample_id = samples, t(scores), check.names = FALSE)
    write.table(table_out, file.path(dest, "scores.tsv"), sep = "\t", quote = FALSE, row.names = FALSE,
                col.names = TRUE)
    for (group in names(groups)) table_out[[group]] <- sprintf("%.17g", table_out[[group]])
    write.table(table_out, file.path(dest, "scores-roundtrip.tsv"), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = TRUE)
    jsonlite::write_json(statistics(scores, sex), file.path(dest, "results.json"), pretty = TRUE,
                         auto_unbox = TRUE, digits = 16)
}
