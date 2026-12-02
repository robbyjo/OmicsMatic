# Prepare public cortex spot counts for release comparisons. See docs/bayesspace.md.
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(Matrix))
library(rhdf5)
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
f <- args[1]
dir.create(args[2],recursive=FALSE)
stopifnot(file.info(f)$size == 903201417)
read <- function(key) as.vector(h5read(f,key))
catcol <- function(key) read(paste0(key,"/categories"))[read(paste0(key,"/codes"))+1L]
samples <- catcol("obs/sample")
row <- read("obs/array_row")
col <- read("obs/array_col")
spots <- read("obs/spot_id")
xy <- h5read(f, "obsm/spatial")
symbols <- catcol("raw/var/SYMBOL")
ids <- read("raw/var/ENSEMBL")
genes <- scater::uniquifyFeatureNames(ids, symbols)
ptr <- read("raw/X/indptr")
idx <- read("raw/X/indices")
val <- read("raw/X/data")
stopifnot(all(is.finite(val) & val==trunc(val) & val>0), length(val)==length(idx),
    tail(ptr,1)==length(idx), nrow(xy)==2, ncol(xy)==length(spots))
counts <- new("dgCMatrix", p=as.integer(ptr), i=as.integer(idx), x=as.double(val),
    Dim=as.integer(c(length(genes),length(spots))), Dimnames=list(genes,spots))
select <- function(s) {
    i <- which(samples==s)
    distance <- (row[i]-median(row[i]))^2 + ((col[i]-median(col[i]))/sqrt(3))^2
    sort(i[order(distance, spots[i])[seq_len(96)]])
}
selected <- unlist(lapply(c("DH1a","DH2a","DH3a","DH4a"),select), use.names=FALSE)
sce <- SingleCellExperiment(assays=list(counts=counts[,selected]),
    colData=S4Vectors::DataFrame(row=row[selected],col=col[selected],
        imagerow=xy[2,selected],imagecol=xy[1,selected],Sample=samples[selected],row.names=spots[selected]))
stopifnot(all(Matrix::colSums(counts(sce))>0))
saveRDS(sce, file.path(args[2],"joint.rds"))
saveRDS(sce[,sce$Sample=="DH1a"], file.path(args[2],"DH1a.rds"))
write.table(as.data.frame(colData(sce)), file.path(args[2],"spot-selection.tsv"), sep="\t", quote=FALSE)
