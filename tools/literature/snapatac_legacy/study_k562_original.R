# Refit the study's separate published uniform and default model definitions.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3, dir.create(args[3],recursive=FALSE))
suppressPackageStartupMessages({
    library(SnapATAC)
    library(GenomicRanges)
    library(Matrix)
})
options(digits=17)
read.tab <- function(n) read.delim(file.path(args[1],n),stringsAsFactors=FALSE,check.names=FALSE)
emit <- function(df,n) write.table(df,file.path(args[3],n),sep="\t",row.names=FALSE,quote=FALSE)
cells <- read.tab("cells.tsv")$cell
features <- read.tab("features.tsv")
expr <- read.tab("expression.tsv")
stopifnot(identical(expr$cell,cells))
expr <- as.matrix(expr[,-1,drop=FALSE])
m <- methods::as(Matrix::readMM(file.path(args[1],"matrix.mtx")),"CsparseMatrix")
rownames(m) <- features$feature
colnames(m) <- cells
pairs <- read.tab("pairs.tsv")
# This is the exact two-sided coefficient operation in P153's uniform-candidate notebook.
# Split disjoint row chunks to avoid repeated GRanges concatenation during parallel transport.
chunks <- split(seq_len(nrow(pairs)),ceiling(seq_len(nrow(pairs))/1000))
parts <- parallel::mclapply(chunks,function(ix) {
    t(vapply(ix,function(i){
        y <- as.vector(m[pairs$feature[i],])
        x <- expr[,pairs$gene[i]]
        suppressWarnings(summary(stats::glm(y ~ x,family=binomial(link="logit")))$coefficients[2,])
    },numeric(4)))
},mc.cores=8)
fit <- do.call(rbind,parts)
stopifnot(nrow(fit)==nrow(pairs))
colnames(fit) <- c("beta","stde","zvalue","Pval")
emit(data.frame(pairs,fit,logPval=-log10(fit[,"Pval"]),check.names=FALSE),"uniform.tsv")
book <- jsonlite::read_json(args[2], simplifyVector=FALSE)
body <- vapply(book$cells,function(cell) paste(unlist(cell$source),collapse=""),character(1))
definition <- grep("^predictGenePeakPair.modified = function",body,value=TRUE)
stopifnot(length(definition)==1)
eval(parse(text=definition))
snap <- SnapATAC::newSnap()
snap@barcode <- cells
snap@sample <- rep("sample",length(cells))
snap@metaData <- data.frame(row.names=cells)
snap@pmat <- Matrix::t(m)
snap@peak <- GRanges(features$chromosome,IRanges(features$start,features$end),strand=features$strand)
names(snap@peak) <- features$feature
snap@gmat <- Matrix(expr,sparse=TRUE)
windows <- read.tab("windows.tsv")
res <- parallel::mclapply(seq_len(nrow(windows)),function(i){
    w <- windows[i,]
    hits <- predictGenePeakPair.modified(snap,input.mat="pmat",gene.name=w$gene,
              gene.loci=GRanges(w$chromosome,IRanges(w$start,w$end),strand=w$strand),do.par=FALSE)
    data.frame(gene=w$gene,feature=names(hits),beta=hits$beta,stde=hits$stde,zvalue=hits$zvalue,
               Pval=hits$Pval,logPval=hits$logPval,stringsAsFactors=FALSE)
},mc.cores=8)
stopifnot(all(vapply(res,is.data.frame,logical(1))))
emit(do.call(rbind,res),"default.tsv")
writeLines(capture.output(sessionInfo()),file.path(args[3],"session.txt"))
