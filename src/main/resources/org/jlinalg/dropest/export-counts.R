# SPDX-License-Identifier: GPL-3.0-or-later
suppressPackageStartupMessages(library(Matrix))
velocity <- commandArgs(trailingOnly=TRUE)[1] == "true"
data <- readRDS("result.rds")
summarize <- function(x, name, export) {
    stopifnot(inherits(x, "sparseMatrix"))
    genes <- rownames(x)
    cells <- colnames(x)
    stopifnot(length(genes)==nrow(x), length(cells)==ncol(x))
    values <- x@x
    stopifnot(all(is.finite(values)), all(values >= 0), all(values == floor(values)))
    if (export) {
        writeMM(x, paste0(name, ".mtx"))
        writeLines(as.character(genes), paste0(name, ".genes.tsv"), useBytes=TRUE)
        writeLines(as.character(cells), paste0(name, ".cells.tsv"), useBytes=TRUE)
    }
    data.frame(matrix=name, genes=nrow(x), cells=ncol(x), nonzero=nnzero(x), molecules=sum(values))
}
stopifnot(identical(readLines("result.genes.tsv"),as.character(rownames(data$cm))))
stopifnot(identical(readLines("result.cells.tsv"),as.character(colnames(data$cm))))
stopifnot(identical(dim(data$cm),as.integer(scan("result.mtx", skip=1L, comment.char="%", nmax=2L, quiet=TRUE))))
rows <- list(summarize(data$cm, "cm", FALSE), summarize(data$cm_raw, "cm_raw", FALSE))
rm(data)
if (velocity) {
    layers <- readRDS("result.matrices.rds")
    for (name in c("exon","intron","spanning")) rows[[length(rows)+1L]] <- summarize(layers[[name]],name,TRUE)
}
write.table(do.call(rbind,rows), "matrix-summary.tsv", sep="\t", quote=FALSE, row.names=FALSE)
