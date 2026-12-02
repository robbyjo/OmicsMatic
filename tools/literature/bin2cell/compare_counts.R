# Compare Java's sparse output to the operations in CellSegmentationExpression_r.ipynb.
suppressPackageStartupMessages(library(Matrix))
args <- commandArgs(TRUE)
direct <- args[1]
observed <- args[2]
map <- read.delim(args[3], check.names=FALSE, stringsAsFactors=FALSE)
labels <- read.delim(file.path(direct,"labels.tsv"),row.names=1)
raw <- as(readMM(file.path(direct,"raw.mtx")),"CsparseMatrix")
barcodes <- readLines(file.path(direct,"barcodes.tsv"))
stopifnot(length(barcodes)==ncol(raw))
call <- labels[map$barcode,"labels_he_expanded"]
groups <- paste(map$sample,"Cell",call,sep="_")
groups[!is.na(call)&call==0] <- NA
keep <- !is.na(groups)
groups <- groups[keep]
map <- map[keep,,drop=FALSE]
counts <- t(SparseArray::rowsum(t(raw[,match(map$barcode,barcodes),drop=FALSE]),groups))
centroids <- base::rowsum(map[,c("x","y")],groups)
bins <- table(groups)[rownames(centroids)]
centroids <- centroids/as.numeric(bins)
names <- readLines(gzfile(file.path(observed,"barcodes.tsv.gz")))
cells <- read.delim(gzfile(file.path(observed,"cells.tsv.gz")),check.names=FALSE)
got <- as(readMM(gzfile(file.path(observed,"matrix.mtx.gz"))),"CsparseMatrix")
ids <- read.delim(gzfile(file.path(observed,"features.tsv.gz")),header=FALSE)[,1]
stopifnot(setequal(names,colnames(counts)),identical(names,cells$cell),identical(ids,readLines(file.path(direct,"features.tsv"))))
want <- as(counts[,names,drop=FALSE],"CsparseMatrix")
stopifnot(identical(dim(want),dim(got)),max(abs(want-got))==0)
delta <- max(abs(centroids[names,]-cells[,c("x","y")]))
stopifnot(delta<1e-7,all(as.integer(table(groups)[names])==cells$bins))
result <- data.frame(features=nrow(want),cells=ncol(want),assigned_bin_rows=length(groups),nonzero=nnzero(want),raw_umi=sum(want),count_difference=0,centroid_difference=delta,missing_label_bins=sum(is.na(call)),zero_label_bins=sum(call==0,na.rm=TRUE),SparseArray=as.character(packageVersion("SparseArray")))
write.table(result,file.path(direct,"counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
