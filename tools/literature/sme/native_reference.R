# SPDX-License-Identifier: GPL-3.0-or-later
# Two independent oracles: the archived SME package and a dense R matrix calculation.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, as.character(packageVersion("sme"))=="0.0.1")
setwd(args[1])
mode <- match.arg(args[2],c("all","gxg","ld","both","empty"))
library(sme)
options(digits=17)
focals <- c(3L,8L,14L)
X <- as.matrix(read.table("allele2.txt",header=FALSE))
raw <- read.table("trait.txt",header=TRUE,na.strings=c("NA","-9"))$trait
observed <- !is.na(raw)
dosage <- rowMeans(X)
X <- sweep(sweep(X,1,dosage),1,sqrt(dosage*(1-dosage/2)),"/")[,observed,drop=FALSE]
y <- raw[observed]
nonzero <- y != 0
y[nonzero] <- y[nonzero] - mean(y)
K <- crossprod(X) / nrow(X)
I <- diag(length(y))
Z <- as.matrix(read.table("trace.tsv",header=TRUE)[observed,-c(1,2)])
mask <- if (mode=="all") "" else paste0(mode,".h5")
if (nzchar(mask)) create_hdf5_file(mask)
mask_entries <- function(f) {
 included <- unique(as.integer(c(f-1,2,0,6,16,7,9,21)))
 excluded <- as.integer(c(7,21))
 if (mode=="empty") included <- f-1L
 if (mode %in% c("gxg","both","empty")) write_hdf5_dataset(mask,paste0("gxg/",f-1),included)
 if (mode %in% c("ld","both")) write_hdf5_dataset(mask,paste0("ld/",f-1),excluded)
 kept <- if (mode %in% c("gxg","both","empty")) included else 0:(nrow(X)-1L)
 if (mode %in% c("ld","both")) kept <- setdiff(kept,excluded)
 divisor <- if (mode=="all") nrow(X)-1L else length(kept)
 list(use=setdiff(kept+1L,f),divisor=divisor)
}
active <- lapply(focals,mask_entries)
if (mode=="empty") quit(status=0L)
fit <- sme("panel","trait.txt",mask,gxg_indices=focals,chunk_size=3L,n_randvecs=ncol(Z),
           n_blocks=4L,n_threads=1L,rand_seed=123L,log_level="ERROR")
ids <- fit$vc_estimate$id
component <- fit$vc_estimate$component
row <- match(ids,fit$p$id)
p <- vapply(seq_along(ids),function(j)fit$p[[component[j]]][row[j]],numeric(1))
original <- data.frame(id=ids,component=component,vc=fit$vc_estimate$vc_estimate,se=fit$vc_se$vc_se,pve=fit$pve$pve,p=p)
write.table(original,paste0(mode,"-original.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
for (trace in c("exact","probes")) {
 rows <- lapply(seq_along(focals),function(index) {
  f <- focals[index]
  masked <- X[active[[index]]$use,,drop=FALSE]
  G <- crossprod(masked)*tcrossprod(X[f,])/active[[index]]$divisor
  A <- list(K,G,I)
  V <- if(trace=="exact") A else lapply(A,function(a)a%*%Z)
  S <- outer(1:3,1:3,Vectorize(function(i,j)sum(V[[i]]*V[[j]])))
  if(trace=="probes") S <- S/ncol(Z)
  S[1,3] <- S[3,1] <- S[3,3] <- length(y)
  q <- vapply(A,function(a)drop(crossprod(y,a%*%y)),numeric(1))
  theta <- drop(solve(S,q))
  covariance <- Reduce("+",Map("*",A,theta))
  covq <- outer(1:3,1:3,Vectorize(function(i,j)2*drop(t(y)%*%A[[i]]%*%covariance%*%A[[j]]%*%y)))
  se <- suppressWarnings(sqrt(diag(solve(S)%*%covq%*%solve(S))))
  data.frame(id=paste0("v",f),component=c("grm","gxg","error"),vc=theta,se=se,pve=theta/sum(theta),p=1-pnorm(theta/se))
 })
 write.table(do.call(rbind,rows),paste(mode,trace,"tsv",sep="-"),sep="\t",quote=FALSE,row.names=FALSE)
}
