#!/usr/bin/env Rscript
# Export the deposited Assay5 RNA counts and original mapper labels with their barcode alignment.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2L]))
source_sha <- if (exists("sha256sum", envir=asNamespace("tools"), inherits=FALSE)) {
    unname(tools::sha256sum(args[1L]))
} else {
    digest::digest(file=args[1L], algo="sha256", serialize=FALSE)
}
stopifnot(file.info(args[1L])$size == 985869251,
          identical(source_sha, "abc400c17bbbc51cf6df7d67eeaa3a5a4dd9f068ca5e54f7ae119c59f3aa3444"))
dir.create(args[2L], recursive = TRUE)
writeLines(source_sha, file.path(args[2L],"source-sha256.txt"))
obj <- readRDS(args[1L])
assay <- attr(obj, "assays")[["RNA"]]
counts <- attr(assay, "layers")[["counts"]]
layer_names <- function(map) {
    membership <- matrix(as.vector(unclass(map), mode="logical"), nrow=attr(map,"dim")[1],
                         dimnames=attr(map,"dimnames"))
    stopifnot("counts" %in% colnames(membership))
    rownames(membership)[membership[, "counts"]]
}
features <- layer_names(attr(assay, "features"))
barcodes <- layer_names(attr(assay, "cells"))
meta <- attr(obj, "meta.data")
stopifnot(inherits(counts, "dgCMatrix"), identical(dim(counts), c(length(features), length(barcodes))),
          !anyNA(features), !anyDuplicated(features), !anyDuplicated(barcodes),
          setequal(barcodes, rownames(meta)), all(counts@x >= 0),
          all(counts@x == as.integer(counts@x)))
out <- function(name) file.path(args[2L], name)
writeBin(as.integer(counts@x), out("counts.i32"), size=4L, endian="little")
writeBin(counts@i, out("features.i32"), size=4L, endian="little")
writeBin(counts@p, out("indptr.i32"), size=4L, endian="little")
writeLines(features, out("genes.txt"), useBytes=TRUE)
cols <- c("class_name","subclass_name","supertype_name","cluster_name")
labels <- data.frame(cell_id=barcodes, meta[barcodes, cols, drop=FALSE], check.names=FALSE)
write.table(labels, out("author-labels.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
cat(length(features),"features;",length(barcodes),"cells;",length(counts@i),"entries\n")
