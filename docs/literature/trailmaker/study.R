# SPDX-License-Identifier: GPL-3.0-or-later
# Independent sparse Matrix replay of the pre-SCTransform steps in
# https://github.com/allie-burns/2025_Coda_NatureGenetics/blob/v1.1.1/code/2_singleNuclear-RNAseq/2_seurat_processing.R
# Inputs are the combined mouse GSE299740 counts and metadata. This does not
# reproduce alignment, cell calling, SCTransform or the authors' UMAP.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript --vanilla study.R REFERENCE_DIR NEW_OUTPUT_DIR")
Sys.setenv(OMP_NUM_THREADS = 2, OPENBLAS_NUM_THREADS = 2, MKL_NUM_THREADS = 2)
suppressPackageStartupMessages(library(Matrix))
options(warn = 2)
src <- normalizePath(args[[1L]], mustWork = TRUE)
dst <- args[[2L]]
if (file.exists(dst) || !dir.exists(dirname(dst))) stop("Supply a new output directory in an existing parent")
input <- function(suffix) file.path(src, paste0("GSE299740_", suffix))
read_csv <- function(suffix) {
    con <- gzfile(input(suffix), open = "rt")
    on.exit(close(con))
    read.csv(con, stringsAsFactors = FALSE, check.names = FALSE)
}
read_matrix <- function() {
    con <- gzfile(input("count_matrix.mtx.gz"), open = "rt")
    on.exit(close(con))
    x <- readMM(con)
    if (length(readLines(con, n = 1L))) stop("Unexpected data after Matrix Market entries")
    x
}
write_tsv <- function(x, name) {
    write.table(x, file.path(dst, name), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = TRUE, na = "NA")
}
cells <- read_csv("cell_metadata.csv.gz")
features <- read_csv("all_genes.csv.gz")
stopifnot(names(cells)[1L] == "bc_wells", names(features)[2L] == "gene_name",
          !anyNA(cells$bc_wells), !anyDuplicated(cells$bc_wells),
          !anyNA(features$gene_id), !anyDuplicated(features$gene_id),
          all(c("gene_count", "tscp_count", "sample") %in% names(cells)))

# Seurat 5.2.1 ReadParseBio and ReadMtx use column 1 of the cell table and
# column 2 of the feature table in file order. Preserve the sublibrary suffix.
symbols <- features$gene_name
missing <- is.na(symbols)
if (any(missing)) {
    message("Replacing ", sum(missing), " missing symbols with IDs as in ReadMtx")
    symbols[missing] <- features$gene_id[missing]
}
symbols <- make.unique(symbols)
# SeuratObject CheckFeaturesNames runs after make.unique.
symbols <- gsub("[_|]", "-", symbols)
stopifnot(!anyDuplicated(symbols))

message("Reading combined GSE299740 Matrix Market file with Matrix ", packageVersion("Matrix"))
raw <- read_matrix()
stopifnot(inherits(raw, "dgTMatrix"), nrow(raw) == nrow(cells),
          ncol(raw) == nrow(features), !anyNA(raw@x), min(raw@x) >= 0)
entries <- length(raw@x)
zeros <- sum(raw@x == 0)
# Compressed sparse conversion sums repeated coordinates, as in ReadMtx.
by_cell <- as(t(raw), "CsparseMatrix")
repeats <- entries - length(by_cell@x)
if (zeros > 0) by_cell <- drop0(by_cell)
initial_genes <- diff(by_cell@p)
initial_umi <- as.numeric(colSums(by_cell))
if (zeros > 0 || repeats > 0) {
    affected <- which(tabulate(raw@i + 1L, nbins = nrow(raw)) != initial_genes)
    for (idx in head(affected, 10L)) {
        p <- which(raw@i == idx - 1L)
        ids <- raw@j[p] + 1L
        extra <- duplicated(ids) | duplicated(ids, fromLast = TRUE) | raw@x[p] == 0
        message("Repeated or zero entries at cell row ", idx, " (", cells$bc_wells[idx],
                "), feature columns ", paste(ids[extra], collapse = ","),
                ", values ", paste(raw@x[p[extra]], collapse = ","))
    }
}
rm(raw)
invisible(gc())
message("Entries ", entries, ", repeated coordinates ", repeats, ", explicit zeros ", zeros,
        ", positive positions ", sum(initial_genes), ", UMI total ", sum(initial_umi))
bad <- which(initial_genes != cells$gene_count | initial_umi != cells$tscp_count)
message("Metadata differences in genes ", sum(initial_genes != cells$gene_count),
        ", UMI ", sum(initial_umi != cells$tscp_count))
for (idx in head(bad, 10L)) {
    message("Row ", idx, " (", cells$bc_wells[idx], ") genes matrix/metadata ",
            initial_genes[idx], "/", cells$gene_count[idx], ", UMI matrix/metadata ",
            initial_umi[idx], "/", cells$tscp_count[idx])
}

# SeuratObject v5 .CreateStdAssay.list applies min.features before min.cells.
# Counts are nonnegative, coalesced and have no explicitly stored zeros.
eligible <- initial_genes >= 100L
selected <- by_cell[, eligible, drop = FALSE]
rm(by_cell)
invisible(gc())
positive <- tabulate(selected@i + 1L, nbins = nrow(features))
keep <- positive >= 20L
counts <- selected[keep, , drop = FALSE]
rm(selected)
invisible(gc())
genes <- rep(NA_integer_, nrow(cells))
umi <- mt_umi <- rep(NA_real_, nrow(cells))
genes[eligible] <- diff(counts@p)
umi[eligible] <- colSums(counts)
is_mt <- grepl("^mt-", symbols[keep])
mt_umi[eligible] <- colSums(counts[is_mt, , drop = FALSE])
# Match PercentageFeatureSet's evaluation order and the strict paper-script cutoffs.
percent_mt <- mt_umi / umi * 100
pass <- eligible & genes > 300 & genes < 10000 & umi > 500 & umi < 100000 & percent_mt < 1
stopifnot(!anyNA(pass))
message("Eligible cells ", sum(eligible), ", kept features ", sum(keep),
        ", kept mt features ", sum(is_mt), ", cells after filtering ", sum(pass))
print(table(sample = cells$sample, pass = pass))

if (!dir.create(dst)) stop("Cannot create output directory")
write_tsv(data.frame(barcode = cells$bc_wells, initial_genes, initial_umi, eligible,
                     genes, umi, mt_umi, pass), "cells.tsv")
write_tsv(data.frame(id = features$gene_id, symbol = symbols, cells = positive,
                     keep = keep), "features.tsv")
