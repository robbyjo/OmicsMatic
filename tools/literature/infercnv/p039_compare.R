# Compare original and packaged fits from the same complete counts, including fitted chr6 and HMM calls.
entry <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value=TRUE))
stopifnot(length(entry)==1L)
source(file.path(dirname(normalizePath(entry)), "p039_posterior.R"))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4L)
suppressPackageStartupMessages(library(infercnv))
suppressPackageStartupMessages(library(Matrix))
stopifnot(as.character(packageVersion("infercnv")) == "1.3.3")
direct <- normalizePath(args[[1]])
packaged <- normalizePath(args[[2]])
inputs <- normalizePath(args[[3]])
target <- args[[4]]
stopifnot(!file.exists(target))
actual <- normalizePath(file.path(packaged, "results", "upstream"))
first <- readRDS(file.path(direct, "run.final.infercnv_obj"))
second <- readRDS(file.path(actual, "run.final.infercnv_obj"))
reference <- first@expr.data
observed <- second@expr.data
stopifnot(identical(dimnames(reference), dimnames(observed)),
          identical(first@gene_order, second@gene_order),
          identical(first@reference_grouped_cell_indices, second@reference_grouped_cell_indices),
          identical(first@observation_grouped_cell_indices, second@observation_grouped_cell_indices))
max_abs <- 0
unequal <- 0
for (start in seq.int(1L, nrow(reference), by=256L)) {
    ix <- start:min(start + 255L, nrow(reference))
    delta <- as.matrix(reference[ix,,drop=FALSE]) - as.matrix(observed[ix,,drop=FALSE])
    stopifnot(all(is.finite(delta)))
    max_abs <- max(max_abs, abs(delta))
    unequal <- unequal + sum(delta != 0)
}
group_table <- read.delim(file.path(packaged, "results", "cells.tsv"), check.names=FALSE, stringsAsFactors=FALSE)
gene_table <- read.delim(file.path(packaged, "results", "genes.tsv"), check.names=FALSE, stringsAsFactors=FALSE)
original_groups <- read.delim(file.path(inputs, "annotations.tsv"), header=FALSE,
                              col.names=c("cell", "group"), colClasses="character", stringsAsFactors=FALSE)
ref_groups <- readLines(file.path(inputs, "reference-groups.txt"))
match_group <- original_groups$group[match(group_table$cell, original_groups$cell)]
stopifnot(identical(group_table$cell, colnames(reference)), identical(gene_table$gene, rownames(reference)),
          all(group_table$group == match_group),
          all(group_table$role == ifelse(match_group %in% ref_groups, "reference", "observation")))
chr6 <- which(as.character(first@gene_order$chr) == "chr6")
stopifnot(length(chr6)>0, identical(rownames(first@gene_order), rownames(reference)))
regions <- function(obj) {
    m <- obj@expr.data
    clones <- obj@observation_grouped_cell_indices
    stopifnot(all(c("tumour-1", "tumour-2") %in% names(clones)))
    memberships <- c(clones[c("tumour-1","tumour-2")],
                     list(all_reference=unname(unlist(obj@reference_grouped_cell_indices))))
    lapply(memberships, function(cells) {
        block <- as.matrix(m[chr6,cells,drop=FALSE])
        cell_means <- colMeans(block)
        list(cells=length(cells), chromosome6_mean=mean(block),
             median_of_chr6_cell_means=unname(median(cell_means)),
             quartiles_of_chr6_cell_means=unname(quantile(cell_means, c(0.25,0.75))))
    })
}
profiles <- regions(first)
secondary <- regions(second)
marginal <- function(profile) profile[["tumour-1"]]$chromosome6_mean-profile[["tumour-2"]]$chromosome6_mean
patterns <- "(pred_cnv_(regions|genes)\\.dat|cell_groupings|genes_used\\.dat)$"
keys <- function(folder) sort(list.files(folder, pattern=patterns, recursive=TRUE))
files <- union(keys(direct), keys(actual))
stopifnot(any(grepl("pred_cnv_regions", files)), any(grepl("pred_cnv_genes",files)))
sha <- function(path) strsplit(system2("sha256sum", shQuote(path), stdout=TRUE), " ", fixed=TRUE)[[1]][1]
tabs <- lapply(setNames(as.list(files), files), function(key) {
    paths <- c(file.path(direct, key), file.path(actual, key))
    exists <- file.exists(paths)
    if (!all(exists)) return(list(present_direct=exists[1], present_packaged=exists[2], same_bytes=FALSE))
    hashes <- vapply(paths, sha, "")
    report <- list(bytes_direct=unname(file.size(paths[1])), bytes_packaged=unname(file.size(paths[2])),
                   sha256_direct=unname(hashes[1]), sha256_packaged=unname(hashes[2]), same_bytes=hashes[1]==hashes[2])
    if (grepl("pred_cnv_regions|pred_cnv_genes", key)) {
        source <- read.delim(paths[1], check.names=FALSE, stringsAsFactors=FALSE)
        packed <- read.delim(paths[2], check.names=FALSE, stringsAsFactors=FALSE)
        report$rows_direct <- nrow(source)
        report$rows_packaged <- nrow(packed)
        report$same_records <- identical(source, packed)
        if (grepl("regions", key)) {
            report$chromosome_6_direct <- source[source$chr == "chr6",,drop=FALSE]
            report$chromosome_6_packaged <- packed[packed$chr == "chr6",,drop=FALSE]
        }
    }
    report
})
receipt <- list(infercnv_version=as.character(packageVersion("infercnv")), R=R.version.string,
                fitted_genes=nrow(reference), fitted_cells=ncol(reference), measured_values=length(reference),
                dropped_cells_from_secondary=length(setdiff(original_groups$cell, colnames(reference))),
                chromosome6_genes=length(chr6), chromosome6_fitted_coordinate_span=range(first@gene_order[chr6,c("start","stop")]),
                exact_axis_ids=TRUE, exact_gene_order=TRUE, exact_reference_and_tumour_membership=TRUE,
                numerical_compare=list(finite_values=TRUE, unequal_values=unequal, max_absolute_difference=max_abs),
                fitted_chr6=list(direct=profiles, packaged=secondary, direct_tumour1_minus_tumour2=marginal(profiles),
                                 packaged_tumour1_minus_tumour2=marginal(secondary),
                                 figure_direction_matches_both=marginal(profiles)<0 && marginal(secondary)<0),
                bayesian_posterior=compare_posterior(direct,actual),
                hmm_comparisons=tabs, all_hmm_tables_identical=all(vapply(tabs, function(x) isTRUE(unname(x$same_bytes)), logical(1))))
jsonlite::write_json(receipt, target, pretty=TRUE, auto_unbox=TRUE, digits=16)
