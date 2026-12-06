# SPDX-License-Identifier: GPL-3.0-or-later
# Independent, direct call to the installed SnapATAC function on generated qualification inputs.
args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages({library(SnapATAC); library(GenomicRanges); library(Matrix)})
stopifnot(as.character(packageVersion("SnapATAC"))=="1.0.0")
input <- args[1]; output <- args[2]; mode <- if(length(args)>2) args[3] else "links"
read <- function(name) read.delim(file.path(input,paste0(name,".tsv")),check.names=FALSE,stringsAsFactors=FALSE,
                                 colClasses="character",quote="",na.strings="NA")
features <- read("features"); cells <- read("cells")$cell; expr <- read("expression")
expr <- expr[match(cells,expr$cell),,drop=FALSE]
M <- as(Matrix::t(Matrix::readMM(file.path(input,"matrix.mtx"))),"CsparseMatrix")
M <- as(M, "dMatrix"); dimnames(M) <- list(cells,features$feature)
x <- SnapATAC::newSnap(); x@pmat <- M
x@peak <- GenomicRanges::GRanges(features$chromosome,IRanges::IRanges(as.integer(features$start),as.integer(features$end)),strand=features$strand)
names(x@peak) <- features$feature
values <- do.call(cbind, lapply(expr[-1],as.numeric))
dimnames(values) <- list(cells,colnames(expr)[-1])
x@gmat <- as(Matrix::Matrix(values,sparse=TRUE),"dgCMatrix")
warnings <- character()
results <- withCallingHandlers({
    if(mode=="links") {
        w <- read("windows")
        do.call(rbind,lapply(seq_len(nrow(w)),function(i) {
            loc <- GenomicRanges::GRanges(w$chromosome[i],IRanges::IRanges(as.integer(w$start[i]),as.integer(w$end[i])),strand=w$strand[i])
            hit <- SnapATAC::predictGenePeakPair(x,input.mat="pmat",gene.name=w$gene[i],gene.loci=loc,do.par=FALSE)
            data.frame(gene=w$gene[i],feature=names(hit),beta=hit$beta,stde=hit$stde,zvalue=hit$zvalue,Pval=hit$Pval,logPval=hit$logPval)
        }))
    } else {
        p <- read("pairs")
        do.call(rbind,lapply(seq_len(nrow(p)),function(i) {
            y <- as.numeric(x@pmat[,p$feature[i]]); z <- as.numeric(x@gmat[,p$gene[i]])
            row <- summary(glm(y~z,family=binomial(link="logit")))$coefficients[2,]
            data.frame(gene=p$gene[i],feature=p$feature[i],beta=row[1],stde=row[2],zvalue=row[3],Pval=row[4],logPval=-log10(row[4]))
        }))
    }
}, warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
options(digits=17)
write.table(results,file.path(output,"links.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(unique(warnings),file.path(output,"warnings.txt"))
