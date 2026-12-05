# Original inferCNV 1.3.3 public R interface, independent of the Java bridge.
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(infercnv))
suppressPackageStartupMessages(library(Matrix))
stopifnot(as.character(packageVersion("infercnv")) == "1.3.3")
if (args[[1]] == "direct") {
    inputs <- normalizePath(args[[2]])
    output <- args[[3]]
    stopifnot(!dir.exists(output))
    path <- function(name) file.path(inputs, name)
    counts <- as(readMM(path("counts.mtx")), "CsparseMatrix")
    rownames(counts) <- readLines(path("features.txt"))
    colnames(counts) <- readLines(path("cells.txt"))
    groups <- readLines(path("reference-groups.txt"))
    set.seed(as.integer(args[[5]]))
    obj <- infercnv::CreateInfercnvObject(raw_counts_matrix=counts,
        annotations_file=path("annotations.tsv"), gene_order_file=path("gene-order.tsv"),
        ref_group_names=groups)
    fit <- infercnv::run(obj, out_dir=output, cutoff=0.1, cluster_by_groups=TRUE, denoise=TRUE,
        HMM=TRUE, num_threads=as.integer(args[[4]]), no_plot=TRUE)
    stopifnot(file.exists(file.path(output, "run.final.infercnv_obj")))
} else {
    stop("Use direct with input directory, new output directory, threads and seed.")
}
