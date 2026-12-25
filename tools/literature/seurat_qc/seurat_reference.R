# SPDX-License-Identifier: GPL-3.0-or-later
# Read single-layer GEO controls, evaluating the two pinned numeric functions directly.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
src <- args[1]
files <- list.files(args[2], pattern = "^GSM[0-9]+_athero_human_[0-9]+[.]txt[.]gz$", full.names = TRUE)
stopifnot(length(files) == 15L, !file.exists(args[3]))
suppressPackageStartupMessages(library(Matrix))
options(digits = 17)
loadOne <- function(file, name) {
    statements <- parse(file.path(src, file), keep.source = FALSE)
    matches <- Filter(function(s) {
        is.call(s) && identical(s[[1]], as.name("<-")) &&
        identical(s[[2]], as.name(name)) && identical(s[[3]][[1]], as.name("function"))
    }, as.list(statements))
    stopifnot(length(matches) == 1L)
    eval(matches[[1]][[3]], envir = globalenv())
}
count <- loadOne("object.R", ".CalcN.default")
percent <- loadOne("seurat.R", "PercentageFeatureSet")
# Single counts layer only. Supply accessors, not the two computations.
`%||%` <- function(a,b) if (is.null(a)) b else a
Layers <- function(object, search) "counts"
LayerData <- function(object, assay, layer) object$x
`[[.qc` <- function(x, i, ...) if (missing(i)) x$meta else structure(list(x=x$x),class="rna")
`[.rna` <- function(x,i,...) x$x
evaluate <- function(x, sid, policy) {
    calc <- count(x)
    meta <- data.frame(nCount_RNA=calc$nCount, row.names=colnames(x))
    obj <- structure(list(x=x,meta=meta),class="qc")
    mt <- percent(obj, pattern="^MT-", assay="RNA")
    keep <- calc$nFeature >= 300 & calc$nCount >= 50000 & calc$nCount <= 750000 & mt <= 10
    data.frame(dataset=sid, cell=colnames(x), policy=policy, nCount_RNA=calc$nCount,
               nFeature_RNA=calc$nFeature, percent.mt=mt, keep=keep, row.names=NULL)
}
for (file in files) {
    id <- sub("_.*", "", basename(file))
    probe <- gzfile(file, "rt")
    n <- length(strsplit(readLines(probe, n=1L), "\t", fixed=TRUE)[[1]])
    close(probe)
    handle <- gzfile(file, "rt")
    x <- read.delim(handle, header = TRUE, row.names = 1, check.names = FALSE,
                    comment.char = "", na.strings = character(), colClasses = c("character",rep("integer",n)))
    close(handle)
    stopifnot(!anyDuplicated(names(x)), !anyNA(x))
    x <- as.matrix(x)
    stopifnot(is.integer(x), all(x>=0))
    both <- rbind(evaluate(x, id, "include"), evaluate(x[!startsWith(rownames(x),"ERCC-"),,drop=FALSE], id, "exclude"))
    write.table(both,file=args[3],append=file!=files[1],sep="\t",row.names=FALSE,
                col.names=file==files[1],quote=FALSE)
    cat(id, ncol(x), sum(both$keep), "\n")
    rm(x,both)
    invisible(gc())
}
