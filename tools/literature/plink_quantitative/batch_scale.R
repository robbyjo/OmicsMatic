# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla batch_scale.R JAVA JAR NEW
# Generated observations only, with a P175-sized design and candidate panel.
args <- commandArgs(TRUE)
stopifnot(length(args)==3, !dir.exists(args[3]))
java <- normalizePath(args[1],mustWork=TRUE)
jar <- normalizePath(args[2],mustWork=TRUE)
stopifnot(dir.create(args[3]))
setwd(args[3])
set.seed(175)
options(digits=17,scipen=12)
n <- 74854L
k <- 30L
m <- 168L
ids <- paste0("s",seq_len(n))
snps <- paste0("v",seq_len(m))
traits <- paste0("t",seq_len(k))
cov <- c("age","sex","bmi","batch",paste0("pc",1:10),"h1","h2")
X <- cbind(sample(30:75,n,TRUE),rbinom(n,1,.45),rnorm(n,25,4),rbinom(n,1,.52),
           matrix(rnorm(n*10),n),rbinom(n,1,.07),rbinom(n,1,.03))
colnames(X) <- cov
G <- matrix(rbinom(n*m,2,.35),n,m)
Y <- matrix(rnorm(n*k),n,k) + .25*X[,2] + .02*X[,1]
for (i in seq_len(k)) Y[,i] <- Y[,i] + .045*G[,i] - .03*G[,k+i]
colnames(Y) <- traits
tsv <- function(d,name,header=TRUE)write.table(d,name,sep="\t",quote=FALSE,row.names=FALSE,col.names=header)
tsv(data.frame("F",ids,0,0,1,-9),"panel.fam",FALSE)
tsv(data.frame(1,snps,0,seq_len(m)*100,"A","G"),"panel.bim",FALSE)
f <- file("panel.bed","wb")
writeBin(as.raw(c(108,27,1)),f)
for(j in seq_len(m)){
  a <- matrix(c(c(3,2,0)[G[,j]+1],0,0),nrow=4)
  writeBin(as.raw(a[1,]+4*a[2,]+16*a[3,]+64*a[4,]),f)
}
close(f)
tsv(data.frame(fid="F",iid=ids,X,Y),"traits.tsv")
hepatic <- 18:23
design <- function(i) if(i %in% hepatic) cov else cov[1:14]
tsv(data.frame(trait=traits,covariates=vapply(seq_len(k),function(i)paste(design(i),collapse=","),"")),"map.tsv")
status <- system2(java,c("-Xmx3g","-jar",shQuote(jar),"plink-tools","--task","quantitative",
            "--model","scan-all","--engine","native","--cohort","traits.tsv","--bfile","panel",
            "--genome-build","GRCh37","--transform","trait-int","--rank-method","midpoint",
            "--covariates",paste(cov,collapse=","),"--trait-covariates","map.tsv","--missing","error",
            "--adjust","global-bh","--out","result","--no-log","--no-config"))
stopifnot(status==0)
tab <- function(name) read.delim(paste0("result/",name,".tsv"),check.names=FALSE,stringsAsFactors=FALSE)
a <- tab("results")
adj <- tab("adjusted")
stopifnot(nrow(a)==m*k,nrow(adj)==m*k,all(a$n==n),all(a$a1=="A"),all(a$a2=="G"),
          identical(a$id,rep(snps,each=k)),identical(a$trait,rep(traits,m)),
          identical(a$id,adj$id),identical(a$trait,adj$trait),all(a$round==1),
          nrow(tab("issues"))==0,nrow(tab("rounds"))==k)
Z <- apply(Y,2,function(y)qnorm((rank(y)-.5)/n))
ranks <- max(abs(as.matrix(tab("transformed")[,traits])-Z))
B <- SE <- P <- matrix(NA_real_,k,m)
for (idx in list(setdiff(seq_len(k),hepatic),hepatic)) {
  x <- cbind(1,X[,design(idx[1])])
  designQR <- qr(x)
  df <- n-ncol(x)-1L
  stopifnot(all(a$df[a$trait %in% traits[idx]]==df))
  y <- qr.resid(designQR,Z[,idx])
  g <- qr.resid(designQR,G)
  gg <- colSums(g*g)
  b <- sweep(crossprod(y,g),2,gg,"/")
  rss <- matrix(colSums(y*y),nrow=length(idx),ncol=m)-sweep(b*b,2,gg,"*")
  se <- sqrt(sweep(rss/df,2,gg,"/"))
  B[idx,] <- b
  SE[idx,] <- se
  P[idx,] <- 2*pt(-abs(b/se),df)
}
errors <- c(ranks=ranks,beta=max(abs(a$beta-c(B))),se=max(abs(a$se-c(SE))),
            statistic=max(abs(a$t-c(B/SE))),p=max(abs(a$p-c(P))),
            bh=max(abs(adj$fdr-p.adjust(c(P),"BH"))))
print(errors)
stopifnot(all(is.finite(errors)),max(errors)<1e-8)
tsv(data.frame(name=names(errors),max_absolute_error=unname(errors)),"scale.tsv")
