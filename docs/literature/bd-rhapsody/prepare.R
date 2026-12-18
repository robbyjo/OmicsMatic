# SPDX-License-Identifier: GPL-3.0-or-later
# Export the pinned P051 public counts. The Python launcher verifies the RDS digest first.
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args)==2, !file.exists(args[2]))
data <- readRDS(args[1])
x <- attr(attr(data, "assays")[["RNA"]], "counts")
m <- attr(data, "meta.data")
stopifnot(inherits(x,"dgCMatrix"), ncol(x)==35236L, nrow(x)==25644L, length(x@x)==44488473L,
          identical(colnames(x),rownames(m)), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)),
          all(x@x > 0), all(x@x == floor(x@x)), max(x@x)<.Machine$integer.max)
validObject(x)
totals <- Matrix::colSums(x)
features <- diff(x@p)
mt <- Matrix::colSums(x[startsWith(rownames(x), "mt-"),,drop=FALSE])
pct <- 100*mt/totals
stopifnot(all(totals==m$nCount_RNA),all(features==m$nFeature_RNA),
          all(abs(pct-m$percent_mt)<1e-7), !anyNA(m$Sample_Tag), !anyNA(m$Sample_Name))
target <- args[2]
stopifnot(dir.create(target))
dir.create(file.path(target,"mex"))
writeLines(colnames(x),file.path(target,"mex","barcodes.tsv"))
writeLines(paste(rownames(x),rownames(x),"Gene Expression",sep="\t"),file.path(target,"mex","features.tsv"))
f <- file.path(target,"mex","matrix.mtx")
writeLines(c("%%MatrixMarket matrix coordinate integer general",
             paste(nrow(x),ncol(x),length(x@x))),f)
for (from in seq(1L,ncol(x),by=500L)) {
    columns <- from:min(from+499L,ncol(x))
    index <- seq.int(x@p[from]+1L,x@p[max(columns)+1L])
    block <- data.table(i=x@i[index]+1L,j=rep(columns,features[columns]),k=as.integer(x@x[index]))
    fwrite(block,f,append=TRUE,col.names=FALSE,sep=" ",nThread=2)
}
calls <- data.table(Cell_Index=colnames(x),Sample_Tag=m$Sample_Tag,Sample_Name=m$Sample_Name)
fwrite(calls,file.path(target,"calls.csv"),quote=FALSE)
reference <- data.table(cell=colnames(x),molecules=m$nCount_RNA,detected=m$nFeature_RNA,
                        mitochondrial=mt,percent_mt=m$percent_mt,tag=m$Sample_Tag,sample=m$Sample_Name)
fwrite(reference,file.path(target,"observations.tsv"),quote=FALSE,sep="\t")
cat("P051 deposited counts verified against the study metadata.\n")
