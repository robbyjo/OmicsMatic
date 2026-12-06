# Independent whole-library analysis with the original R implementation.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2, dir.create(args[2], recursive=FALSE))
suppressPackageStartupMessages(library(SnapATAC))
stopifnot(as.character(packageVersion("SnapATAC"))=="1.0.0")
options(digits=17)
read.input <- function(name) read.delim(file.path(args[1],name), check.names=FALSE, stringsAsFactors=FALSE)
write.output <- function(x, name) write.table(x,file.path(args[2],name),row.names=FALSE,quote=FALSE,sep="\t")
cells <- read.input("cells.tsv")$cell
bins <- read.input("features.tsv")
m <- Matrix::readMM(file.path(args[1],"matrix.mtx"))
m <- methods::as(Matrix::t(m),"CsparseMatrix")
dimnames(m) <- list(cells,bins$feature)
snap <- SnapATAC::newSnap()
snap@barcode <- cells
snap@sample <- rep("sample",length(cells))
snap@metaData <- data.frame(row.names=cells)
snap@bmat <- m
snap@feature <- GenomicRanges::GRanges(bins$chromosome,IRanges::IRanges(bins$start,bins$end),strand=bins$strand)
names(snap@feature) <- bins$feature
rm(m,bins)
set.seed(10)
snap <- SnapATAC::runDiffusionMaps(snap,input.mat="bmat",num.eigs=10)
embedding <- snap@smat@dmat
colnames(embedding) <- paste0("DC",seq_len(10))
write.output(data.frame(cell=cells,embedding),"diffusion.tsv")
write.output(data.frame(component=seq_len(10),eigenvalue=snap@smat@sdev),"eigenvalues.tsv")
write.output(data.frame(term=c("intercept","expected","expected_squared"),coefficient=snap@regModel),"regression.tsv")
snap <- SnapATAC::runKNN(snap,eigs.dims=1:10,k=15,save.knn=FALSE)
edges <- Matrix::summary(snap@graph@mat)
write.output(data.frame(cell=cells[edges$i],neighbor=cells[edges$j],weight=edges$x),"neighbors.tsv")
snap <- SnapATAC::runViz(snap,eigs.dims=1:10,method="umap",seed.use=10,tmp.folder=tempdir())
write.output(data.frame(cell=cells,as.matrix(snap@umap),check.names=FALSE),"umap.tsv")
