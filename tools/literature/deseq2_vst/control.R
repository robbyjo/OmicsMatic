# Independent controls for original VST, fast vst and a local regression with a known grid.
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(getRversion())=="4.6.1", as.character(packageVersion("DESeq2"))=="1.52.0")
options(digits=17,warn=1)
set.seed(137)
n <- 2000
means <- exp(runif(n,log(2),log(4000)))
mu <- outer(means,c(.62,.75,.83,.94,1.05,1.14,1.32,1.5))
group <- factor(rep(c("a","b"),each=4))
mu[1:180,group=="b"] <- 2*mu[1:180,group=="b"]
raw <- matrix(rnbinom(length(mu),mu=mu,size=1/(.09+2/means)),ncol=8)
raw[1,] <- 0L
rownames(raw) <- paste0("g",seq_len(nrow(raw)))
colnames(raw) <- paste0("s",seq_len(ncol(raw)))
tab <- function(x,file) write.table(x,file,sep="\t",row.names=FALSE,quote=FALSE)
mat <- function(m,file) tab(data.frame(gene=rownames(raw),m,check.names=FALSE),file)
mat(raw,"raw.tsv")
tab(data.frame(sample=colnames(raw),group=group),"groups.tsv")
dds <- DESeqDataSetFromMatrix(raw, data.frame(group,row.names=colnames(raw)),~group)
dds <- estimateSizeFactors(dds)
tab(data.frame(sample=colnames(raw),size_factor=sprintf("%.17g",sizeFactors(dds))),"ratio.tsv")
for (type in c("mean","parametric","local")) {
  mat(varianceStabilizingTransformation(raw, fitType=type),paste0(type,".tsv"))
}
mat(assay(varianceStabilizingTransformation(dds, blind=FALSE, fitType="mean")), "grouped.tsv")
fast <- vst(raw, nsub=400, fitType="parametric")
mat(fast,"fast.tsv")
base <- rowMeans(counts(dds,normalized=TRUE))
eligible <- which(base>5)
o <- eligible[order(base[eligible])]
selected <- o[round(seq(1,length(o),length.out=400))]
tab(data.frame(gene=rownames(raw)[selected]),"subset.tsv")
other <- estimateSizeFactors(DESeqDataSetFromMatrix(raw,data.frame(row.names=colnames(raw)),~1),type="poscounts")
mat(assay(varianceStabilizingTransformation(other,fitType="local")),"positive.tsv")
tab(data.frame(sample=colnames(raw),size_factor=sprintf("%.17g",sizeFactors(other))),"poscounts.tsv")
cat("Direct controls complete\n")
