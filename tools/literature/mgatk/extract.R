# SPDX-License-Identifier: GPL-3.0-or-later
# Read only the pinned Zenodo HEK293 processed RNA data. Keep the matrix sparse.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
obj <- readRDS(args[1])
md <- attr(obj, "meta.data")
rna <- attr(obj, "assays")$RNA
values <- attr(rna, "layers")$data
membership <- function(key) {
    x <- attr(rna, key)
    labels <- attr(x, "dimnames")
    stopifnot(typeof(x) == "logical", length(labels) == 2)
    attributes(x) <- NULL
    matrix(x, nrow=length(labels[[1]]), dimnames=labels)
}
features <- membership("features")
cells <- membership("cells")
stopifnot(nrow(md) == 8122, identical(rownames(md), rownames(cells)),
          ncol(values) == nrow(md), nrow(values) == nrow(features),
          all(as.matrix(cells)[,"data"]), all(as.matrix(features)[,"data"]))
ids <- paste0("c", seq_len(nrow(md)))
write_tsv <- function(x, name) {
    write.table(x, file.path(args[2], name), sep="\t", row.names=FALSE, quote=FALSE)
}
write_tsv(data.frame(barcode=ids,features=md$nFeature_RNA,mitochondrial_percent=md$percent.mt), "qc.tsv")
write_tsv(data.frame(barcode=ids,depth=md$cov1227,h1227=sprintf("%.17g",md$af1227)), "af.tsv")
x <- as(t(values), "dgCMatrix")
names <- rownames(features)
stopifnot(!anyDuplicated(names))
con <- file(file.path(args[2], "rna.tsv"), "wb")
writeLines(paste(c("gene",ids),collapse="\t"), con)
zeros <- rep("0", length(ids))
for (j in seq_along(names)) {
    ix <- x@p[j] + seq_len(x@p[j+1] - x@p[j])
    row <- zeros
    row[1 + x@i[ix]] <- sprintf("%.17g", x@x[ix])
    writeLines(paste(c(names[j],row),collapse="\t"), con)
}
close(con)
