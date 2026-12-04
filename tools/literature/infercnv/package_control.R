# Independent controls with the original package's public human oligodendroglioma example.
args <- commandArgs(TRUE)
action <- args[[1]]
root <- normalizePath(args[[2]], mustWork=TRUE)
setwd(root)
suppressPackageStartupMessages(library(infercnv))
edition <- as.character(packageVersion("infercnv"))
refs <- c("Microglia/Macrophage", "Oligodendrocytes (non-malignant)")
write_data <- function(x, name) write.table(x, name, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
source_dir <- system.file("extdata", package="infercnv")
if (action == "prepare") {
    read_source <- function(file, ...) read.delim(file.path(source_dir, file), check.names=FALSE, stringsAsFactors=FALSE, ...)
    m <- read_source("oligodendroglioma_expression_downsampled.counts.matrix.gz", row.names=1)
    groups <- read_source("oligodendroglioma_annotations_downsampled.txt", header=FALSE)
    positions <- read_source("gencode_downsampled.EXAMPLE_ONLY_DONT_REUSE.txt", header=FALSE)
    # Source row order within each group, independent of expression values or estimated CNV.
    chosen <- do.call(rbind, lapply(c(refs, "malignant_93", "malignant_97"), function(group)
        head(groups[groups[[2]] == group, ,drop=FALSE], 12L)))
    stopifnot(nrow(chosen) == 48L)
    genes <- subset(positions, V2 %in% c("chr1", "chr7", "chr17", "chr19") & V1 %in% rownames(m))
    counts <- as.matrix(m[genes[[1]], chosen[[1]], drop=FALSE])
    write.table(counts, "counts.tsv", sep="\t", quote=FALSE, col.names=NA)
    Matrix::writeMM(Matrix::Matrix(counts, sparse=TRUE), "counts.mtx")
    writeLines(rownames(counts), "features.txt")
    writeLines(colnames(counts), "cells.txt")
    write_data(genes, "gene-order.tsv")
    write_data(chosen, "annotations.tsv")
    writeLines(refs, "reference-groups.txt")
} else if (action == "direct") {
    profile <- args[[3]]
    format <- args[[4]]
    if (format == "mtx") {
        counts <- methods::as(Matrix::readMM("counts.mtx"), "CsparseMatrix")
        dimnames(counts) <- list(readLines("features.txt"), readLines("cells.txt"))
    } else {
        stopifnot(format == "tsv")
        counts <- as.matrix(read.delim("counts.tsv", row.names=1, check.names=FALSE, stringsAsFactors=FALSE))
    }
    if (profile == "all-cells") options(scipen=100)
    set.seed(3241L)
    obj <- infercnv::CreateInfercnvObject(counts, "gene-order.tsv", "annotations.tsv",
                                          if (profile == "all-cells") NULL else refs)
    dir.create("direct", showWarnings=FALSE)
    if (profile == "i6") {
        # Zero bypasses the stochastic Bayesian posterior filter for this equality check.
        fit <- infercnv::run(obj, out_dir="direct", HMM=TRUE, HMM_type="i6", analysis_mode="samples",
                             denoise=TRUE, cluster_by_groups=TRUE, BayesMaxPNormal=0, num_threads=1L, no_plot=TRUE)
    } else {
        stopifnot(profile %in% c("continuous", "all-cells"))
        fit <- infercnv::run(obj, out_dir="direct", analysis_mode="samples", num_threads=1L, no_plot=TRUE)
    }
    saveRDS(fit, "direct-result.rds")
} else if (action == "compare") {
    profile <- args[[3]]
    expected <- readRDS("direct-result.rds")
    actual <- readRDS("packaged/results/upstream/run.final.infercnv_obj")
    reference <- expected@expr.data
    recovered <- actual@expr.data
    stopifnot(identical(dimnames(reference), dimnames(recovered)),
              identical(as.matrix(reference), as.matrix(recovered)),
              identical(expected@gene_order, actual@gene_order),
              identical(expected@reference_grouped_cell_indices, actual@reference_grouped_cell_indices),
              identical(expected@observation_grouped_cell_indices, actual@observation_grouped_cell_indices))
    cells <- read.delim("packaged/results/cells.tsv", check.names=FALSE, stringsAsFactors=FALSE)
    genes <- read.delim("packaged/results/genes.tsv", check.names=FALSE, stringsAsFactors=FALSE)
    text <- as.matrix(read.delim("packaged/results/expression.tsv.gz", check.names=FALSE, row.names=1))
    stopifnot(identical(cells$cell, colnames(reference)), identical(genes$gene, rownames(reference)),
              identical(dimnames(text), dimnames(reference)), max(abs(text-reference)) < 1e-12)
    for (group in names(expected@reference_grouped_cell_indices)) {
        ix <- expected@reference_grouped_cell_indices[[group]]
        stopifnot(all(cells$role[ix] == "reference"), all(cells$group[ix] == group))
    }
    for (group in names(expected@observation_grouped_cell_indices)) {
        ix <- expected@observation_grouped_cell_indices[[group]]
        stopifnot(all(cells$role[ix] == "observation"), all(cells$group[ix] == group))
    }
    products <- function(d) list.files(d, pattern="pred_cnv_(regions|genes)\\.dat$", recursive=TRUE)
    native <- products("direct")
    stopifnot(identical(native, products("packaged/results/upstream")))
    if (profile == "i6") stopifnot(any(grepl("regions", native)), any(grepl("genes", native)))
    counts <- lapply(setNames(native, native), function(f) {
        direct <- read.delim(file.path("direct",f), check.names=FALSE, stringsAsFactors=FALSE)
        packed <- read.delim(file.path("packaged/results/upstream",f), check.names=FALSE, stringsAsFactors=FALSE)
        stopifnot(identical(direct, packed))
        nrow(direct)
    })
    receipt <- list(package=edition, R=R.version.string, profile=profile, input_format=args[[4]],
                    fitted_genes=nrow(reference), fitted_cells=ncol(reference), values=length(reference),
                    max_abs_native_difference=max(abs(reference-recovered)),
                    max_abs_export_difference=max(abs(text-reference)), reference_cells=sum(cells$role == "reference"),
                    observation_cells=sum(cells$role == "observation"), exact_prediction_tables=counts)
    jsonlite::write_json(receipt, "comparison.json", pretty=TRUE, auto_unbox=TRUE, digits=16)
} else stop("Choose prepare, direct or compare.")
