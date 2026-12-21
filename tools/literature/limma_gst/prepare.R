# SPDX-License-Identifier: GPL-3.0-or-later
# Export both levels of the public human DroNc atlas and match symbols literally.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L)
e <- new.env(parent=emptyenv())
stopifnot(identical(load(args[1], envir=e), "ctd_DRONC_human"))
m <- read.delim(file.path(args[2],"reported.tsv"), colClasses="character", quote="",
                comment.char="", na.strings=character(), check.names=FALSE)
stopifnot(nrow(m)==1162L, !anyDuplicated(m[,c("tissue","feature_id")]))
for (i in 1:2) {
    folder <- file.path(args[2],c("broad","subtypes")[i])
    stopifnot(dir.create(folder))
    x <- e$ctd_DRONC_human[[i]]$specificity
    stopifnot(identical(dim(x), c(15410L, c(10L,15L)[i])), !anyDuplicated(rownames(x)),
              all(is.finite(x)), all(x>=0 & x<=1), max(abs(rowSums(x)-1))<1e-8)
    mat <- data.frame(feature_id=rownames(x), as.data.frame(lapply(as.data.frame(x),
                      function(y) sprintf("%.17g", y))), check.names=FALSE)
    stopifnot(identical(names(mat)[-1],colnames(x)))
    write.table(mat,file.path(folder,"statistics.tsv"), quote=FALSE,sep="\t",row.names=FALSE)
    keep <- m$feature_id %in% rownames(x)
    sets <- m[keep,c("set_id","feature_id")]
    stopifnot(length(unique(sets$set_id))==12L)
    write.table(sets,file.path(folder,"gene-sets.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
    write.table(m[!keep,],file.path(folder,"unmatched.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
}
