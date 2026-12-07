# SPDX-License-Identifier: GPL-3.0-or-later
# The publication driver's analysis functions and dynamic variables share the global environment.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 11L)
release_source <- args[[1]]
if (nzchar(args[[2]])) .libPaths(c(args[[2]], .libPaths()))
chr <- args[[3]]
trait_type <- args[[4]]
groupfile <- if (nzchar(args[[5]])) args[[5]] else NULL
split_list <- function(x) if (nzchar(x)) strsplit(x, ",", fixed = TRUE)[[1]] else NULL
annotation <- split_list(args[[6]])
mafcutoff <- if (is.null(annotation)) NULL else as.numeric(split_list(args[[7]]))
selected_genes <- split_list(args[[8]])
col_co <- as.numeric(args[[9]])
pval_cutoff <- as.numeric(args[[10]])
GC_cutoff <- as.numeric(args[[11]])

skip <- function(message) {
    writeLines(message, "missing-runtime-or-input.txt")
    quit(status = 3L, save = "no")
}
requires <- c("data.table", "dplyr", "SPAtest", "SKAT", "Matrix")
for (package in requires) {
    if (!requireNamespace(package, quietly = TRUE))
        skip(paste("Install", package, "and its prerequisites in the R library selected by --r-library."))
    suppressPackageStartupMessages(library(package, character.only = TRUE))
}
if (!exists("Met_SKAT_Get_Pvalue_Hybrid", envir = asNamespace("SKAT"), inherits = FALSE))
    skip("Install the authors' leelabsg/SKAT fork and provide its library with --r-library. The loaded SKAT lacks Met_SKAT_Get_Pvalue_Hybrid.")
writeLines(capture.output(sessionInfo()), "R-session.txt")
source(release_source, local = .GlobalEnv)

cohorts <- read.delim("cohorts.tsv", colClasses = "character", quote = "", na.strings = character())
n.cohorts <- nrow(cohorts)
gwas_path <- cohorts$gwas
info_path <- cohorts$marker_info
gene_file_prefix <- cohorts$ld_prefix
ancestry <- if ("ancestry" %in% names(cohorts)) as.numeric(cohorts$ancestry) else NULL
# The release copies chr into the output and joins on position and alleles. Check input chromosomes explicitly.
chromosome_id <- function(x) toupper(sub("^chr", "", x, ignore.case = TRUE))
unlabeled <- character()
for (path in unique(c(gwas_path, info_path))) {
    header <- names(data.table::fread(file = path, nrows = 0L))
    column <- header[toupper(header) %in% c("CHR", "CHROM", "#CHROM")]
    if (!length(column)) {
        unlabeled <- c(unlabeled, path)
        next
    }
    values <- data.table::fread(file = path, select = column[[1]], colClasses = "character")[[1]]
    labels <- unique(chromosome_id(values))
    if (length(labels) != 1L || anyNA(labels) || !identical(labels[[1]], chromosome_id(chr)))
        stop("Input chromosome differs from --chr ", chr, " in ", path, ". Observed: ", paste(head(labels), collapse = ", "))
}
if (length(unlabeled))
    writeLines(paste("No chromosome column in", paste(unlabeled, collapse = ", "), "Verify that these files correspond to --chr."), "unlabeled-chromosome.txt")
genes_by_cohort <- lapply(info_path, function(path) {
    markers <- data.table::fread(file = path, select = "Set", colClasses = "character")
    if (!"Set" %in% names(markers)) stop("Marker info has no Set column: ", path)
    unique(markers$Set)
})
all_genes <- unique(unlist(genes_by_cohort, use.names = FALSE))
expected_genes <- if (is.null(selected_genes)) all_genes else selected_genes
if (anyNA(expected_genes) || any(!nzchar(expected_genes)) || any(grepl("[[:cntrl:]/\\\\]", expected_genes)))
    stop("Gene labels must be single filename components in per-gene LD inputs.")
writeLines(expected_genes, "requested-genes.txt")
if (is.null(groupfile)) {
    expected_masks <- "No_Groupfile"
} else {
    mask_grid <- expand.grid(annotation, mafcutoff, stringsAsFactors = FALSE)
    expected_masks <- paste(mask_grid[[1]], mask_grid[[2]], sep = "_")
}
writeLines(expected_masks, "requested-masks.txt")

# Upstream treats a missing gene matrix as an empty cohort contribution. Record those cases.
analyzed_genes <- intersect(expected_genes, all_genes)
if (!length(analyzed_genes)) stop("None of the requested genes occur in the cohort marker tables.")
matrix_inventory <- lapply(seq_len(n.cohorts), function(i) {
    files <- paste0(gene_file_prefix[[i]], analyzed_genes, ".txt")
    present <- file.exists(files) & !dir.exists(files)
    digest <- rep(NA_character_, length(files))
    digest[present] <- unname(tools::md5sum(files[present]))
    if (anyNA(digest[present])) stop("Could not read per-gene LD content for cohort ", i)
    data.frame(cohort = i, gene = analyzed_genes, present_in_markers = analyzed_genes %in% genes_by_cohort[[i]],
               present = present, path = files, md5 = digest, stringsAsFactors = FALSE)
})
matrices <- do.call(rbind, matrix_inventory)
write.table(matrices, "ld-inputs.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
if (!any(matrices$present)) skip("Restore per-gene LD files for the requested genes and verify the ld_prefix in each cohort row.")
missing_expected <- sum(matrices$present_in_markers & !matrices$present)
if (missing_expected > 0L)
    writeLines(paste(missing_expected, "gene/cohort LD matrices named by the marker tables were absent. The release treats these as empty; check ld-inputs.tsv and restore missing matrices before interpretation."), "missing-ld.txt")

options(warn = 1)
output_path <- "upstream-results.tsv"
withCallingHandlers(
    Run_MetaSAIGE(n.cohorts, chr, gwas_path, info_path, gene_file_prefix, col_co, output_path,
                  ancestry, trait_type, groupfile, annotation, mafcutoff,
                  pval_cutoff = pval_cutoff, GC_cutoff = GC_cutoff, verbose = FALSE,
                  selected_genes = selected_genes),
    warning = function(w) {
        if (!file.exists("runtime-warning.txt"))
            writeLines(conditionMessage(w), "runtime-warning.txt")
    })
