# SPDX-License-Identifier: GPL-3.0-or-later
# Evaluate the installed CRAN release in its own process. No package installation.
args <- commandArgs(TRUE)
lib <- args[1]
version <- args[2]
library(poolr, lib.loc=lib)
stopifnot(packageDescription("poolr", lib.loc=lib)$Version == version)
options(digits=17)
write.tsv <- function(x, file) write.table(x, file, sep="\t", quote=FALSE, row.names=FALSE)
precise <- function(x) sprintf("%.17g", x)
mat <- function(x) {
    y <- as.data.frame(matrix(precise(x), nrow=nrow(x)))
    names(y) <- colnames(x)
    data.frame(trait=colnames(x),y,check.names=FALSE)
}

methods <- c("nyholt","liji","gao","galwey")
if (version=="1.2-0") methods <- c(methods,"chen")
check <- function(key, r=NULL, ev=NULL, ga=.995, ch=7) {
    spectrum <- if (is.null(r)) ev else eigen(r)$values
    write.tsv(data.frame(eigenvalue=precise(spectrum)),paste0(key,".spectrum"))
    selected <- if (is.null(r)) setdiff(methods,"chen") else methods
    get.m <- function(method) {
        params <- if (method=="gao") list(C=ga) else if (method=="chen") list(C=ch) else list()
        input <- if (is.null(r)) list(eigen=ev) else list(R=r)
        do.call(poolr::meff,c(input,list(method=method),params))
    }
    m <- vapply(selected,get.m,numeric(1))
    write.tsv(data.frame(method=selected,count=m,threshold=precise(5e-8/m)),paste0(key,".ref"))
}
matrix.check <- function(key,r,...) {
    colnames(r) <- paste0("x",seq_len(ncol(r)))
    write.tsv(mat(r),paste0(key,".tsv"))
    check(key,r,...)
}
matrix.check("grid",as.matrix(grid2ip.ld))
matrix.check("identity",diag(4),ga=.5)
matrix.check("indefinite",matrix(c(1,.9,.9,.9,1,-.9,.9,-.9,1),3,3))
set.seed(1729)
for (k in c(36,38)) {
    # Dimension controls only. None of these are R049 participant data.
    g <- matrix(rnorm(160*5),160,5)
    y <- g %*% matrix(rnorm(5*k),5,k) + matrix(rnorm(160*k),160,k)
    matrix.check(paste0("dimension",k),cor(y),ga=.9,ch=2.25)
}
for (key in c("direct","signed")) {
    ev <- if (key=="direct") c(.2,1,2.8,0) else c(.45,1.6,-.05,2)
    write.tsv(data.frame(eigenvalue=ev),paste0(key,".tsv"))
    check(key,ev=ev)
}
# Introduce missing measurements into twelve columns of the synthetic 38-trait panel.
x <- y[,1:12]
colnames(x) <- paste0("g",seq_len(ncol(x)))
x[seq(1,nrow(x),by=7),1] <- NA
x[seq(3,nrow(x),by=8),5] <- NA
write.tsv(data.frame(id=paste0("s",seq_len(nrow(x))),x),"traits.tsv")
x <- as.matrix(read.delim("traits.tsv",row.names=1))
for (kind in c("complete","pairwise")) {
    r <- cor(x,use=if (kind=="complete") "complete.obs" else "pairwise.complete.obs")
    v <- if (kind=="complete") x[complete.cases(x),] else x
    n <- crossprod(1*(!is.na(v)))
    write.tsv(mat(r),paste0(kind,".cor"))
    write.tsv(mat(n),paste0(kind,".n"))
    check(kind,r)
}
