# SPDX-License-Identifier: GPL-3.0-or-later
# Source the named fork without replacing any of its numerical functions.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2, requireNamespace("plyr", quietly=TRUE))
src <- normalizePath(args[1])
setwd(args[2])
for (file in c("internal.R", "dist2.R", "affinityMatrix.R", "SNF.R", "spectralClustering.r",
               "calNMI.R", "concordanceNetworkNMI.R")) source(file.path(src, "R", file))
options(digits=17)
put <- function(x, dest) {
  write.table(x, file=dest, row.names=FALSE, col.names=FALSE, quote=FALSE, sep="\t")
}
matrixFile <- function(x, name) {
  id <- sprintf("point%03d",seq_len(nrow(x)))
  colnames(x) <- paste0("f",seq_len(ncol(x)))
  write.table(data.frame(obs_id=id,x),file=name,row.names=FALSE,quote=FALSE,sep="\t")
  # Compare exactly the decimal inputs on disk.
  as.matrix(read.delim(name,check.names=FALSE,row.names=1))
}
cluster <- function(w, dest) {
  table <- vapply(w, function(m) as.integer(spectralClustering(m,2)), integer(nrow(w[[1]])))
  put(table,file.path(dest,"labels.tsv"))
  if (length(w)>1) put(concordanceNetworkNMI(w,2),file.path(dest,"nmi.tsv"))
}
check <- function(distances, dest) {
  dir.create(dest)
  layers <- lapply(distances, function(d) affinityMatrix(d, K=20, sigma=0.3))
  for (i in seq_along(distances)) {
    put(distances[[i]], file.path(dest,paste0(i,"-d.tsv")))
    put(layers[[i]], file.path(dest,paste0(i,"-a.tsv")))
  }
  if (length(layers)>1) {
    fused <- SNF(layers,K=20,t=16)
    put(fused,file.path(dest,"fusion.tsv"))
    layers <- c(layers,list(fused))
  }
  cluster(layers,dest)
}
boundary <- as.matrix(read.delim("boundaries.tsv",check.names=FALSE,row.names=1))
stopifnot(identical(dim(boundary),c(29L,14178L)),all(is.finite(boundary)))
v <- apply(boundary,2,var)
keep <- sort(order(-v,seq_along(v))[seq_len(ceiling(ncol(boundary)*.4))])
writeLines(as.character(keep),"retained.txt")
x <- boundary[,keep]
check(list(dist2(x,x)), "published")
load(file.path(src,"data","Data1.rda"))
load(file.path(src,"data","Data2.rda"))
d <- lapply(list(matrixFile(Data1,"one.tsv"),matrixFile(Data2,"two.tsv")),function(x) dist2(x,x))
check(d,"examples")
# Exercise two binary and two continuous layers without claiming study overlap.
set.seed(195)
n <- 53
z <- rep(0:2,length.out=n)
features <- function(i) {
  x <- matrix(rnorm(17*n),n,17) + outer(z,rnorm(17))
  y <- matrixFile(x,paste0("score",i,".tsv"))
  dist2(y,y)
}
binary <- function(i) {
  x <- matrix(runif(61*n),n,61) < plogis(outer(z-1,rnorm(61)))
  y <- matrixFile(x*1,paste0("call",i,".tsv"))
  as.matrix(dist(y,method="binary"))
}
check(list(features(1),features(2),binary(1),binary(2)),"mixed")
writeLines(c(R.version.string,as.character(packageVersion("plyr"))),"R-version.txt")
