# Extract both SVZ RNA assay representations with full-library normalization.
suppressPackageStartupMessages(library(SeuratObject))
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(trailingOnly = TRUE)
stage <- normalizePath(args[[1]])
src <- readRDS(file.path(stage, "refs", "multi_intergrated_seurat_Dec2020.rds"))
assay <- src@assays$RNA
genes <- scan(file.path(stage, "analysis", "panel.txt"), what = character(), quiet = TRUE)
metadata <- src@meta.data
stopifnot(identical(colnames(assay@counts), rownames(metadata)), identical(dimnames(assay@counts), dimnames(assay@data)))
for (field in c("counts", "data")) {
    mat <- slot(assay, field)
    eligible <- rowMeans(mat > 0) > 0.01
    sums <- colSums(mat[eligible, , drop = FALSE])
    keep.cells <- sums > 0
    genes.lower <- tolower(rownames(mat))
    ix <- which(eligible & genes.lower %in% tolower(genes))
    stopifnot(!anyDuplicated(genes.lower[ix]))
    partial <- as.matrix(mat[ix, keep.cells, drop = FALSE])
    scaled <- log1p(sweep(partial, 2L, sums[keep.cells] / median(sums[keep.cells]), "/"))
    colnames(scaled) <- colnames(mat)[keep.cells]
    rownames(scaled) <- genes.lower[ix]
    path <- file.path(stage, "analysis", paste0("buckley-",field,".tsv.gz"))
    con <- gzfile(path, "wt")
    write.table(t(scaled), con, sep="\t", quote=FALSE, col.names=NA, row.names=TRUE)
    close(con)
    cat(field, "source genes", nrow(mat), "eligible", sum(eligible), "source cells", ncol(mat), "eligible cells", sum(keep.cells),
        "panel overlap", length(ix), "median input total", median(sums[keep.cells]), "\n")
}
write.table(metadata[,c("Celltype.LowRes","hash.ID","Age")], file.path(stage,"analysis","buckley-metadata.tsv"), sep="\t", quote=FALSE, col.names=NA)
