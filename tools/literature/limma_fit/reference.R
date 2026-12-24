# SPDX-License-Identifier: GPL-3.0-or-later
# Rebuild independent controls in an empty directory using the installed Bioconductor package.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L, !file.exists(args[1]), dir.create(args[1]))
library(limma)
stopifnot(packageVersion("limma")=="3.68.5")
options(digits=17, scipen=0)
out <- args[1]
put <- function(file,x) write.table(x,file,sep="\t",quote=FALSE,row.names=FALSE)
matrixfile <- function(folder,file,key,y) {
    z <- data.frame(id=rownames(y),y,check.names=FALSE)
    names(z)[1] <- key
    put(file.path(folder,paste0(file,".tsv")),z)
}
one <- function(key,y,x,w=NULL,cm=NULL,trend=FALSE,lfc=NULL,counts=NULL) {
    d <- file.path(out,key)
    stopifnot(dir.create(d),identical(colnames(y),rownames(x)))
    matrixfile(d,"expression","feature",y)
    matrixfile(d,"design","sample",x)
    if(!is.null(counts)) matrixfile(d,"counts","feature",counts)
    if(!is.null(w)) matrixfile(d,"weights","feature",w)
    if(!is.null(cm)) matrixfile(d,"contrasts","term",cm)
    put(file.path(d,"settings.tsv"),data.frame(trend=trend,lfc=if(is.null(lfc)) NA else lfc))
    f <- lmFit(y,x,weights=w)
    if(!is.null(cm)) f <- contrasts.fit(f,cm)
    b <- if(is.null(lfc)) eBayes(f,trend=trend) else treat(f,lfc=lfc,trend=trend)
    n <- nrow(y)
    m <- ncol(b)
    v <- data.frame(feature=rownames(y),mean=b$Amean,df_residual=b$df.residual,variance=b$sigma^2,
                    df_prior=b$df.prior,prior=b$s2.prior,posterior=b$s2.post,df_total=b$df.total)
    put(file.path(d,"variance.tsv"),v)
    flat <- function(z) as.vector(t(z))
    q <- vapply(seq_len(m),function(j) p.adjust(b$p.value[,j],"BH"),numeric(n))
    ans <- data.frame(feature=rep(rownames(y),each=m),test=rep(colnames(b),n),
        estimate=flat(b$coefficients),unscaled_se=flat(b$stdev.unscaled),
        moderated_se=flat(b$stdev.unscaled*sqrt(b$s2.post)),t=flat(b$t),p=flat(b$p.value),p_bh=flat(q),
        B=if(is.null(lfc)) flat(b$lods) else NA,
        effect_prior=if(is.null(lfc)) rep(b$var.prior,n) else NA)
    put(file.path(d,"results.tsv"),ans)
    if(is.null(lfc)) {
        fstat <- classifyTestsF(b,fstat.only=TRUE)
        joint <- data.frame(feature=rownames(y),df1=attr(fstat,"df1"),df2=attr(fstat,"df2"),
                            F=b$F,p=b$F.p.value,p_bh=p.adjust(b$F.p.value,"BH"))
        put(file.path(d,"joint.tsv"),joint)
    }
    cat(key,n,m,range(b$df.prior),sum(q<=0.05),"\n")
}

set.seed(247)
n <- 18
g <- 530
x <- cbind(Intercept=1,group=rep(c(0,1,0),6),batch=rep(c(0,0,1),6),score=rnorm(n))
rownames(x) <- paste0("s",seq_len(n))
z <- matrix(rnorm(g*n),g,n)
y <- rnorm(g,4,2)+z*exp(rnorm(g,0,.55))+outer(rep(c(-2,0,1.25,0,0),106),x[,"group"])
dimnames(y) <- list(paste0("f",seq_len(g)),rownames(x))
cm <- cbind(difference=c(0,1,-1,0),average=c(0,.5,.5,0))
rownames(cm) <- colnames(x)
w <- matrix(runif(n*g,.3,2.1),g,n,dimnames=dimnames(y))
one("all",y,x)
one("contrast",y,x,cm=cm)
one("weighted",y,x,w,cm)
one("trend",y,x,trend=TRUE)
one("weighted_trend",y,x,w,cm,TRUE)
one("treat",y,x,w,cm,TRUE,log2(1.5))
one("zero_threshold",y,x,cm=cm,lfc=0)
one("short",y[1:2,],x,cm=cm)
yp <- y[1:64,1:10]
xp <- cbind(model.matrix(~0+factor(rep(1:5,each=2))),visit=rep(0:1,5))
dimnames(xp) <- list(colnames(yp),c(paste0("pair",1:5),"visit"))
pair <- matrix(c(rep(0,5),1),6,1,dimnames=list(colnames(xp),"follow_up"))
one("paired",yp,xp,cm=pair)
yp[1,] <- 0
one("zero_variance",yp,xp,cm=pair)
yy <- matrix(c(1,2,4,5,3,6),8,6,byrow=TRUE,
             dimnames=list(paste0("flat",1:8),paste0("s",1:6)))
xx <- cbind(intercept=1,case=rep(0:1,each=3))
rownames(xx) <- colnames(yy)
one("infinite",yy,xx)

# Independent software exercise on deposited P228 bulk counts. These are not pseudobulk.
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
stopifnot(all(sub("-.*","",colnames(raw))==map[colnames(raw),"condition"]))
pool <- sub("-[abc]$","",colnames(raw))
counts <- t(rowsum(t(raw[rowSums(raw)>=10,]),pool,reorder=FALSE))
stopifnot(identical(dim(counts),c(36923L,7L)))
xx <- cbind(Intercept=1,SMS=as.integer(grepl("^SMS-",colnames(counts))))
rownames(xx) <- colnames(counts)
cc <- matrix(c(0,1),2,1,dimnames=list(colnames(xx),"SMS_minus_Ctrl"))
vv <- voom(counts,xx,plot=FALSE)
dimnames(vv$weights) <- dimnames(counts)
one("neuron",vv$E,xx,vv$weights,cc,counts=counts)

# Compare calls from the three P195 GEO statistics files. Preserve complete gene sets.
comp <- c("G4.wrt.G3","SHH.wrt.G3","SHH.wrt.G4")
rr <- lapply(comp,function(k) {
    f <- file.path(args[3],paste0("GSE246125_limma.",k,".tsv.gz"))
    a <- read.delim(f,check.names=FALSE,quote="",comment.char="",stringsAsFactors=FALSE)
    stopifnot(nrow(a)==31432L,!anyDuplicated(a$gene_id))
    a
})
ids <- rr[[1]]$gene_id
extract <- function(key) {
    z <- vapply(rr,function(a) {
        stopifnot(setequal(ids,a$gene_id))
        a[[key]][match(ids,a$gene_id)]
    },numeric(length(ids)))
    dimnames(z) <- list(ids,comp)
    z
}
p <- extract("pval")
beta <- extract("log2FC")
published <- extract("padj")
d <- file.path(out,"P195")
stopifnot(dir.create(d))
matrixfile(d,"p-values","feature",p)
matrixfile(d,"effects","feature",beta)
matrixfile(d,"published","feature",published)
for (method in c("separate","global","hierarchical")) {
    ans <- decideTests(p,method=method,adjust.method="BH",p.value=.05,coefficients=beta)
    matrixfile(d,method,"feature",as.matrix(ans) + 0L)
}
q <- apply(p,2,p.adjust,method="BH")
matrixfile(d,"q","feature",q)
cat("P195",range(abs(q-published)),colSums(q<=.05),"\n")
