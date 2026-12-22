# SPDX-License-Identifier: GPL-3.0-or-later
# Read stored reduction matrices only. The caller verifies the GEO file before deserialization.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[[2L]]))
suppressPackageStartupMessages(library(Seurat))
obj <- readRDS(args[[1L]])
reductions <- attr(obj, "reductions", exact = TRUE)
get_matrix <- function(reduction) attr(reduction, "cell.embeddings", exact = TRUE)
stopifnot(length(reductions) > 0, dir.create(args[[2L]]))
inventory <- do.call(rbind, lapply(names(reductions), function(nm) {
    v <- reductions[[nm]]
    x <- get_matrix(v)
    data.frame(reduction = nm, rows = nrow(x), columns = ncol(x),
               assay = as.character(attr(v, "assay.used", exact = TRUE))[1L])
}))
write.table(inventory, file.path(args[[2L]],"inventory.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
print(inventory)
commands <- attr(obj,"commands",exact=TRUE)
for (key in grep("^FindMultiModalNeighbors",names(commands),value=TRUE)) {
    params <- attr(commands[[key]],"params",exact=TRUE)
    for (nm in c("reduction.list","dims.list","k.nn","knn.range","prune.SNN","sd.scale","smooth","l2.norm"))
        if (!is.null(params[[nm]])) print(list(name=nm,value=params[[nm]]))
}
idx <- which(inventory$columns >= 49 & inventory$rows >= 512)
for (j in idx) {
    x <- get_matrix(reductions[[j]])
    if (j == idx[1L]) {
        all_ids <- rownames(x)
        stopifnot(length(all_ids)==nrow(x),!anyDuplicated(all_ids),!anyNA(all_ids))
        sample_ids <- all_ids[round(seq(1,nrow(x),length.out=512L))]
    }
    ids <- rownames(x)
    stopifnot(!anyDuplicated(ids),setequal(ids,all_ids))
    sub <- x[match(sample_ids,ids),,drop=FALSE]
    stopifnot(all(is.finite(sub)))
    d <- data.frame(cell=sprintf("L%04d",seq_along(sample_ids)),stringsAsFactors=FALSE)
    for (k in seq_len(ncol(sub))) d[[paste0("dim",k)]] <- sprintf("%.17g",sub[,k])
    write.table(d,file.path(args[[2L]],paste0("reduction-",j,".tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
