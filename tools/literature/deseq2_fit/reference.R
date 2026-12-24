# SPDX-License-Identifier: GPL-3.0-or-later
# Unmodified DESeq2 reference for the fixed-dispersion matrix fits.
args <- commandArgs(TRUE)
if (length(args)!=2L) stop("Usage: reference.R NEW_DIR bulkRNA-seq.zip")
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
one <- function(tag,y,X,norm,disp=NULL,red=NULL,alternative="greaterAbs",
                trend="parametric",minmu=0.5,alpha=0.1,filtering=TRUE,cooks=TRUE) {
  d <- file.path(root,tag)
  stopifnot(dir.create(d),identical(colnames(y),rownames(X)))
  put <- function(tab,name) write(tab,file.path(d,paste0(name,".tsv")))
  by.gene <- function(x) data.frame(gene=rownames(y),x,check.names=FALSE)
  put(by.gene(y),"counts")
  put(data.frame(sample=rownames(X),X,check.names=FALSE),"design")
  obj <- DESeqDataSetFromMatrix(y,data.frame(row.names=colnames(y)),design=X)
  if (is.matrix(norm)) {
    normalizationFactors(obj) <- norm
    put(by.gene(norm),"normalization-factors")
  } else {
    sizeFactors(obj) <- norm
    put(data.frame(sample=colnames(y),sizeFactor=norm),"size-factors")
  }
  if (is.null(disp)) {
    obj <- estimateDispersions(obj,modelMatrix=X,fitType=trend,minmu=minmu,quiet=TRUE)
  } else dispersions(obj) <- disp
  put(data.frame(gene=rownames(y),dispersion=dispersions(obj)),"dispersions")
  if (is.null(red)) {
    obj <- nbinomWaldTest(obj,modelMatrix=X,betaPrior=FALSE,minmu=minmu,quiet=TRUE)
  } else {
    stopifnot(identical(rownames(red),colnames(y)))
    put(data.frame(sample=rownames(red),red,check.names=FALSE),"reduced")
    obj <- nbinomLRT(obj,full=X,reduced=red,minmu=minmu,quiet=TRUE)
  }
  coefficient <- tail(colnames(X),1)
  res <- results(obj,name=coefficient,independentFiltering=filtering,alpha=alpha,
                 cooksCutoff=cooks,altHypothesis=alternative)
  put(by.gene(as.data.frame(res)),"expected")
  put(by.gene(assays(obj)[["mu"]]),"mu")
  put(by.gene(assays(obj)[["H"]]),"hat")
  put(by.gene(assays(obj)[["cooks"]]),"cooks")
  meta <- mcols(obj)
  it <- meta$betaIter
  stopifnot(length(it)==nrow(y))
  put(data.frame(gene=rownames(y),maxCooks=meta$maxCooks,deviance=meta$deviance,iterations=it),"diagnostics")
  put(data.frame(coefficient,alternative,minmu,filtering,cooks,alpha),"settings")
  cat(tag,nrow(y),ncol(y),sum(is.na(res$pvalue)),sum(res$padj<alpha,na.rm=TRUE),
      "iterations",max(it,na.rm=TRUE),sum(it>=100,na.rm=TRUE),"\n")
  invisible(obj)
}
set.seed(228045)
n <- 24L
ids <- paste0("s",seq_len(n))
g <- 360L
batch <- rep(c(0,1),n/2)
group <- rep(0:1,each=n/2)
X <- cbind(Intercept=1,batch=batch,condition=group)
rownames(X) <- ids
b <- rep(c(0,-1,1,0,2,-2),length.out=g)
sf <- exp(rnorm(n,sd=0.2))
disp <- runif(g,0.03,0.45)
mu <- outer(2^runif(g,3,9),sf)*2^outer(b,group)
y <- matrix(rnbinom(g*n,mu=mu,size=1/disp),g,n,dimnames=list(paste0("row",seq_len(g)),ids))
y[1,] <- 0L
disp[1] <- NA_real_
y[2,] <- 20L
y[2,1] <- 2500L
one("wald",y,X,sf,disp)
one("less",y,X,sf,disp,alternative="less",filtering=FALSE,cooks=FALSE)
one("nested",y,X,sf,disp,red=X[,1:2])
one("joint",y,X,sf,disp,red=X[,1,drop=FALSE],filtering=FALSE)
nf <- matrix(exp(rnorm(g*n,sd=.3)),g,n,dimnames=dimnames(y))
one("offset",y,X,nf,disp,alternative="greater",alpha=0.05)
one("estimated",y,X,sf)
one("mean",y,X,estimateSizeFactorsForMatrix(y,type="poscounts"),trend="mean")
one("local",y,X,estimateSizeFactorsForMatrix(y),trend="local")
# Model terms and reduced comparison follow the published R045 covariate list.
# Simulated covariates. No original participants or paper results are used.
z <- cbind(Intercept=1,AgeDeath=runif(n,28,80),PMI=runif(n,1,20),RIN=runif(n,5,9),
           Sex=batch,Race=rep(0:1,each=3,length.out=n),condition=group)
rownames(z) <- ids
one("r045",y,z,sf,disp,red=z[,-7],minmu=1e-6,alpha=0.05)
# Public P228 neuron counts. Explicit interpretation of threshold and groups.
prefix <- "DEG/deseq2/Neuron-control-vs-Neuron-SMS/"
readmember <- function(name,sep) {
  stream <- unz(args[2],paste0(prefix,name),open="r")
  on.exit(close(stream))
  read.table(stream,sep=sep,header=TRUE,check.names=FALSE,row.names=1)
}
raw <- as.matrix(readmember("counts/raw_counts.csv",","))
map <- readmember("testCondition.txt","\t")
stopifnot(identical(dim(raw),c(58143L,20L)),setequal(rownames(map),colnames(raw)),
          all(grepl("^(Ctrl|SMS)-[1-4]-[abc]$",colnames(raw))))
map <- map[colnames(raw),,drop=FALSE]
stopifnot(all(sub("-.*","",colnames(raw))==map$condition))
pool <- sub("-[abc]$","",colnames(raw))
kept <- rowSums(raw)>=10
obj <- DESeqDataSetFromMatrix(raw[kept,],map,design=~1)
pooled <- collapseReplicates(obj,groupby=factor(pool,levels=unique(pool)))
yy <- counts(pooled)
stopifnot(identical(colnames(yy),unique(pool)),ncol(yy)==7L,sum(yy)==sum(raw[kept,]))
for (i in colnames(yy)) stopifnot(all(yy[,i]==rowSums(raw[kept,pool==i,drop=FALSE])))
xx <- cbind(Intercept=1,SMS=as.integer(grepl("^SMS-",colnames(yy))))
rownames(xx) <- colnames(yy)
sf <- estimateSizeFactorsForMatrix(yy)
neuron <- one("neuron",yy,xx,sf,alternative="less")
retries <- mcols(neuron)$betaIter >= 100
stopifnot(sum(retries)==35L)
idx <- c(which(retries)[1],which(!retries)[1:9])
one("retry",yy[idx,],xx,sf,disp=dispersions(neuron)[idx],filtering=FALSE)
