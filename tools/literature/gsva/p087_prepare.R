#!/usr/bin/env Rscript
# Recover the expression-only part of P087 from the deposited matrix, annotation and human DE table.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
work <- normalizePath(args[1])
source_dir <- file.path(work, "sources")
suppressPackageStartupMessages({
    library(GEOquery)
    library(Biobase)
})
author <- readLines(file.path(source_dir, "MDM_ActivationConditions_Analysis.R"), warn = FALSE)
between <- function(first, last) {
    a <- match(first, author)
    b <- match(last, author)
    stopifnot(!is.na(a), !is.na(b), b >= a)
    author[a:b]
}
data <- getGEO(filename = file.path(source_dir, "GSE47189-GPL6947_series_matrix.txt.gz"),
               getGPL = TRUE, AnnotGPL = TRUE, destdir = source_dir)
full_arrays <- ncol(data)
full_probes <- nrow(data)
eval(parse(text = between("fvarLabels(data) <- make.names(fvarLabels(data))", "mat <- t(mat[,-1])")))
stopifnot(full_arrays == 384L, ncol(mat) == 67L, !anyDuplicated(rownames(mat)), all(is.finite(mat)))
de <- as.data.frame(readxl::read_xlsx(file.path(source_dir, "P087-table.xlsx"),
                                      sheet = "Suppl. Table 11", skip = 2))
stopifnot(all(c("feature", "avg_log2FC") %in% names(de)), !anyNA(de$avg_log2FC), !anyDuplicated(de$feature))
genelists <- de
lists <- list()
eval(parse(text = between("genelists <- genelists[order(-genelists$avg_log2FC),]",
                          "lists[[\"SAMac2vSAMac1_top100\"]] <- genelists$feature[1:100]")))
ranked <- sort(de$avg_log2FC)
stopifnot(ranked[100] != ranked[101], tail(ranked, 101)[1] != tail(ranked, 101)[2])
stopifnot(length(lists) == 2L, all(lengths(lists) == 100L), !length(intersect(lists[[1]], lists[[2]])))
gmt <- vapply(names(lists), function(nm) paste(c(nm, "P087 human Supplementary Table 11", lists[[nm]]), collapse = "\t"), "")
writeLines(gmt, file.path(work, "human-samac-signatures.gmt"))
out <- gzfile(file.path(work, "macrophage-expression.tsv.gz"), "wt", compression = 3)
writeLines(paste(c("sample_id", rownames(mat)), collapse = "\t"), out)
for (i in seq_len(ncol(mat))) writeLines(paste(c(colnames(mat)[i], sprintf("%.17g", mat[, i])), collapse = "\t"), out)
close(out)
counts <- table(arrays$title)
metadata <- list(paper="P087", manuscript_figure="7c", original_series="GSE47189", platform="GPL6947",
                 normalization="limma::normalizeBetweenArrays over all GPL6947 arrays; original signed expression values were supplied directly.",
                 input_arrays=full_arrays, input_probes=full_probes, retained_monocyte_macrophage_arrays=nrow(arrays),
                 result_conditions=ncol(mat), result_genes=nrow(mat), conditions_with_given_replicate_count=as.list(table(as.integer(counts))),
                 human_de_worksheet="Suppl. Table 11", de_rows=nrow(de), ranking_column="avg_log2FC",
                 rule="Original script independently sorts the same signed human table in descending and ascending order, retaining the first 100 entries each time. Neither selection has a tie at the inclusion boundary.",
                 member_genes=lists, positive_cutoff=tail(ranked,100L)[1], negative_cutoff=ranked[100],
                 matched_genes=lapply(lists, intersect, rownames(mat)),
                 versions=as.list(vapply(c("GEOquery", "limma", "Biobase", "readxl"), function(n) as.character(packageVersion(n)), "")))
jsonlite::write_json(metadata, file.path(work, "preparation.json"), pretty=TRUE, auto_unbox=TRUE, digits=16)
saveRDS(list(matrix=mat, gene_sets=lists), file.path(work,"original-input.rds"))
