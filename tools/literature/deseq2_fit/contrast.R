# SPDX-License-Identifier: GPL-3.0-or-later
# Unmodified DESeq2 reference for the numeric Wald contrasts.
args <- commandArgs(TRUE)
if (length(args)!=2L) stop("Usage: contrast.R NEW_DIR PREPARED_GSE50760")
suppressPackageStartupMessages(library(DESeq2))
stopifnot(packageVersion("DESeq2")=="1.52.0")
root <- args[1]
if (!dir.create(root,recursive=FALSE)) stop("Choose a new directory")
options(digits=17,scipen=15)
write <- function(tab, file) {
  for (i in seq_along(tab)) if (is.numeric(tab[[i]]))
    tab[[i]] <- ifelse(is.na(tab[[i]]),"NA",sprintf("%.17g",tab[[i]]))
  write.table(tab,file,sep="\t",quote=FALSE,row.names=FALSE,na="NA",fileEncoding="UTF-8")
}
reference <- function(y,X,norm,disp=NULL,minmu=.5) {
  stopifnot(identical(colnames(y),rownames(X)))
  dds <- DESeqDataSetFromMatrix(y,data.frame(row.names=colnames(y)),design=X)
  if (is.matrix(norm)) normalizationFactors(dds) <- norm else sizeFactors(dds) <- norm
  if (is.null(disp)) {
    dds <- estimateDispersions(dds,modelMatrix=X,minmu=minmu,quiet=TRUE)
    disp <- dispersions(dds)
  } else dispersions(dds) <- disp
  dds <- nbinomWaldTest(dds,modelMatrix=X,betaPrior=FALSE,minmu=minmu,quiet=TRUE)
  stopifnot(identical(resultsNames(dds),colnames(X)))
  function(tag,w,alt="greaterAbs",threshold=0,filtering=TRUE,cooks=TRUE,alpha=.1) {
    dest <- file.path(root,tag)
    stopifnot(dir.create(dest),length(w)==ncol(X))
    put <- function(tab,key) write(tab,file.path(dest,paste0(key,".tsv")))
    gene <- function(x) data.frame(gene=rownames(y),x,check.names=FALSE)
    res <- results(dds,contrast=as.numeric(w),altHypothesis=alt,lfcThreshold=threshold,
                   minmu=minmu,cooksCutoff=cooks,independentFiltering=filtering,alpha=alpha)
    put(gene(y),"counts")
    put(data.frame(sample=colnames(y),X,check.names=FALSE),"design")
    put(data.frame(coefficient=colnames(X),weight=w),"contrast")
    put(data.frame(gene=rownames(y),dispersion=disp),"dispersions")
    if (is.matrix(norm)) put(gene(norm),"normalization-factors") else
      put(data.frame(sample=colnames(y),sizeFactor=norm),"size-factors")
    put(gene(as.data.frame(res)),"expected")
    zeroed <- DESeq2:::contrastAllZeroNumeric(dds,w) & !mcols(dds)$allZero
    put(data.frame(gene=rownames(y)[zeroed]),"zeroed")
    put(data.frame(alt,threshold,minmu,filtering,cooks,alpha,n=nrow(y)),"settings")
    cat(tag,nrow(y),"NA",sum(is.na(res$pvalue)),"selected",sum(res$padj<alpha,na.rm=TRUE),
        "zeroed",sum(zeroed),"max iter",max(mcols(dds)$betaIter,na.rm=TRUE),"\n")
  }
}

set.seed(12098)
n <- 24L
g <- 360L
id <- paste0("s",seq_len(n))
B <- rep(c(0,1,0),each=8)
C <- rep(c(0,0,1),each=8)
batch <- rep(0:1,n/2)
X <- cbind(Intercept=1,B=B,C=C,batch=batch)
rownames(X) <- id
sf <- exp(rnorm(n,sd=.2))
disp <- runif(g,.04,.35)
mu <- outer(2^runif(g,3,8),sf)*2^outer(rep(c(0,0,0,-1,1,2),length.out=g),C-B)
y <- matrix(rnbinom(n*g,mu=mu,size=1/disp),g,n,dimnames=list(paste0("g",seq_len(g)),id))
y[1,] <- 0L
disp[1] <- NA_real_
y[2,] <- 20L
y[2,1] <- 4000L
compare <- reference(y,X,sf,disp)
compare("pair",c(0,-1,1,0))
compare("average",c(0,.5,.5,0),"greater",.3,FALSE,FALSE)
compare("equivalence",c(0,1,-1,0),"lessAbs",1,alpha=.05)
compare("joint",c(0,-1,1,1),"greaterAbs2014",.4)
compare("negative",c(0,-1,0,0),"less",.2)
compare("unit",c(0,0,1,0))
nf <- matrix(exp(rnorm(g*n,sd=.25)),g,n,dimnames=dimnames(y))
Z <- cbind(X,Bbatch=batch*B,Cbatch=batch*C)
interactions <- reference(y,Z,nf,disp,minmu=1e-6)
interactions("interaction",c(0,-1,1,0,-1,1),"greaterAbs",.5)
interactions("difference",c(0,0,0,0,1,-1),"greaterAbsUPSHOT",.7)
# Transformed design: the two nonzero columns cancel for the last group.
Z <- cbind(Intercept=1,U=B+C,V=-C)
rownames(Z) <- id
y[3,] <- as.integer(C*12)
sparse <- reference(y,Z,sf,disp)
sparse("zero",c(0,1,-1))
sparse("zero_less",c(0,1,-1),"less")
sparse("same_sign",c(0,1,1))

# Independent real-data benchmark with explicit patient adjustment. Use the
# complete family passing a prespecified abundance screen in every sample.
meta <- read.delim(file.path(args[2],"samples.tsv"),check.names=FALSE)
raw <- as.matrix(read.csv(file.path(args[2],"counts.csv"),row.names=1,check.names=FALSE))
stopifnot(identical(colnames(raw),meta$sample),all(table(meta$Patient,meta$Tissue)==1L),
          identical(dim(raw),c(39376L,54L)))
rownames(meta) <- meta$sample
meta$Tissue <- relevel(factor(meta$Tissue),"Normal")
meta$Patient <- factor(meta$Patient)
keep <- rowSums(sweep(raw,2,colSums(raw),"/")*1e6 >= 1)==ncol(raw)
raw <- raw[keep,,drop=FALSE]
X <- model.matrix(~ Tissue + Patient,meta)
colnames(X)[1] <- "Intercept"
w <- as.numeric(colnames(X)=="TissueMetastasis")-as.numeric(colnames(X)=="TissuePrimary")
stopifnot(sum(abs(w))==2,ncol(X)==20)
human <- reference(raw,X,estimateSizeFactorsForMatrix(raw))
human("paired",w,alpha=.05)
