# Synthetic posterior comparison with the authors' unmodified h2gene.R.
args <- commandArgs(TRUE)
library(susieR)
source(args[1])
options(digits=17,scipen=99)
set.seed(8399)
x <- matrix(rnorm(600*12),600)
x[,2] <- x[,1]*0.6 + x[,2]*0.8
y <- x[,1]*0.8 - x[,2]*0.7 + x[,6]*0.8 + x[,11]*0.3 + rnorm(600)
fit <- susie(x,y,L=5)
stopifnot(fit$converged)
id <- paste0("v",seq_len(ncol(x)))
ld <- cov(scale(x))
diag(ld) <- 1
colnames(ld) <- id
pos <- seq(10000,120000,10000)
g <- data.frame(gene=c("pair","overlap","wide","single","empty"),
                start=c(20000,18000,10000,111000,150000), end=c(20000,50000,110000,111000,150000))
mask <- sapply(seq_len(nrow(g)),function(i) pos>=g$start[i]-10000 & pos<=g$end[i]+10000)
colnames(mask) <- g$gene
set.seed(312)
est <- h2gene(fit,ld,mask)
set.seed(312)
b <- t(susie_get_posterior_samples(fit,500)$b)
colnames(b) <- id
emit <- function(x,f) write.table(x,file=f,sep="\t",quote=FALSE,row.names=FALSE)
emit(data.frame(variant=id,position=pos),"variants.tsv")
emit(data.frame(variant=id,ld)[12:1,],"ld.tsv")
emit(data.frame(draw=1:500,b[,12:1]),"draws.tsv")
emit(g,"genes.tsv")
emit(data.frame(draw=rep(1:500,each=nrow(g)),gene=rep(g$gene,500),
                hsq=c(t(est$hsq)),ncausal=c(t(est$ncausal))),"expected.tsv")
emit(data.frame(gene=g$gene,mean=colMeans(est$hsq),sd=apply(est$hsq,2,sd),
                causes=colMeans(est$ncausal)),"stats.tsv")
print(packageVersion("susieR"))
