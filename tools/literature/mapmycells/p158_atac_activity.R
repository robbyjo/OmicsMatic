#!/usr/bin/env Rscript
# Build endogenous mouse gene activity for a frozen, previously called set of barcodes.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 6L) stop("Usage: p158_atac_activity.R PEAK_MATRIX.h5 FRAGMENTS.tsv.gz GENCODE.gtf.gz NEW_OUTPUT [ensembl|symbol] [workers]")
gene_id_type <- if (length(args) >= 5L) match.arg(args[[5]], c("ensembl", "symbol")) else "ensembl"
workers <- if (length(args) == 6L) as.integer(args[[6]]) else 1L
if (is.na(workers) || workers < 1L) stop("Use a positive worker count.")
matrix_path <- normalizePath(args[[1]], mustWork = TRUE)
fragments <- normalizePath(args[[2]], mustWork = TRUE)
annotation_path <- normalizePath(args[[3]], mustWork = TRUE)
out <- args[[4]]
if (dir.exists(out) || !dir.create(out, mode = "0700")) stop("Supply a new output directory")
if (!file.exists(paste0(fragments, ".tbi"))) stop("Index the coordinate-sorted BGZF using tabix -p bed")
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(rtracklayer)
})
stopifnot(as.character(packageVersion("Signac")) == "1.14.0")
counts <- Read10X_h5(matrix_path, use.names = FALSE, unique.features = FALSE)
if (is.list(counts)) counts <- counts[["Peaks"]]
stopifnot(inherits(counts, "dgCMatrix"), !anyDuplicated(colnames(counts)))
mouse_chr <- paste0("chr", c(1:19, "X", "Y", "M"))
n_peaks <- nrow(counts)
counts <- counts[sub(":.*", "", rownames(counts)) %in% mouse_chr, , drop = FALSE]
tx <- import(annotation_path, format = "gtf", feature.type = "transcript")
tx <- tx[as.character(seqnames(tx)) %in% mouse_chr]
tx$gene_id <- sub("\\.[0-9]+$", "", tx$gene_id)
tx$gene_biotype <- as.character(tx$gene_type)
frag <- CreateFragmentObject(path = fragments, cells = setNames(colnames(counts), colnames(counts)), validate.fragments = TRUE)
assay <- CreateChromatinAssay(counts = counts, sep = c(":", "-"), annotation = tx, fragments = frag)
obj <- CreateSeuratObject(counts = assay, assay = "ATAC")
if (workers > 1L) future::plan(future::multicore, workers = workers)
activity <- if (gene_id_type == "symbol") GeneActivity(obj, assay = "ATAC") else GeneActivity(obj, assay = "ATAC", gene.id = TRUE)
saveRDS(activity, file.path(out, "original-activity.rds"), compress = FALSE)
raw_ids <- unname(as.character(colnames(activity)))
expected_ids <- unname(as.character(colnames(counts)))
writeLines(raw_ids, file.path(out, "original-barcodes.txt"))
writeLines(expected_ids, file.path(out, "expected-barcodes.txt"))
if (anyDuplicated(raw_ids) || !setequal(raw_ids, expected_ids)) {
  stop(sprintf("Original Signac returned %d distinct barcodes; %d expected, %d absent, %d extra. Inspect the saved original matrix.", length(unique(raw_ids)), length(expected_ids), length(setdiff(expected_ids, raw_ids)), length(setdiff(raw_ids, expected_ids))))
}
same_order <- identical(raw_ids, expected_ids)
activity <- activity[, match(expected_ids, raw_ids), drop = FALSE]
stopifnot(identical(unname(as.character(colnames(activity))), expected_ids), !anyDuplicated(rownames(activity)), all(activity@x >= 0), all(activity@x == as.integer(activity@x)))
Matrix::writeMM(activity, file.path(out, "gene-activity.mtx"))
writeLines(colnames(activity), file.path(out, "barcodes.txt"))
writeLines(rownames(activity), file.path(out, "genes.txt"))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
report <- list(signac = as.character(packageVersion("Signac")), seurat = as.character(packageVersion("Seurat")),
               source_peaks = n_peaks, primary_chromosome_peaks = nrow(counts), barcodes = ncol(activity),
               genes = nrow(activity), original_barcode_order_matches_filtered_matrix = same_order,
               original_barcode_lines_sha256 = digest::digest(file = file.path(out, "original-barcodes.txt"), algo = "sha256"),
               released_barcode_lines_sha256 = digest::digest(file = file.path(out, "expected-barcodes.txt"), algo = "sha256"),
               barcode_sets_identical_before_reindexing = TRUE, nonzero_entries = length(activity@x), zero_sum_barcodes = sum(Matrix::colSums(activity) == 0),
               gene_id_type = gene_id_type, workers = workers,
               annotation = "GENCODE M25 / Ensembl 100; GRCm38 primary mouse chromosomes; gene identifiers without version suffix",
               features = "Default Signac protein-coding genes narrower than 500 kb; 2,000 bp upstream and 0 downstream",
               barcode_selection = "All barcodes in the released filtered peak matrix; no post-publication author QC subset applied")
jsonlite::write_json(report, file.path(out, "ACTIVITY.json"), pretty = TRUE, auto_unbox = TRUE)
