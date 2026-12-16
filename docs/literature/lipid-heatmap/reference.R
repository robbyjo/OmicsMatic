# Independent R034 calculation and archived heatmap.2 on a complete-case subset.
args <- commandArgs(TRUE)
library(gplots)
library(gtools)
plot.dendrogram <- getS3method("plot","dendrogram")
source(args[1])
x <- as.matrix(read.delim("betas.tsv",row.names=1,check.names=FALSE))
signed <- x * sign(x[,"ApoB"])
scaled <- signed / apply(abs(x),1,max)
options(digits=17)
write.table(scaled,"reference.tsv",sep="\t",quote=FALSE,col.names=NA)
pdf("reference.pdf",width=8,height=7)
fit <- heatmap.2(scaled,Rowv=TRUE,Colv=FALSE,dendrogram="row",scale="none",trace="none",
                 density.info="none",col=colorRampPalette(c("#2166AC","white","#B2182B"))(100),
                 breaks=seq(-1,1,length.out=101),cellnote=ifelse(abs(scaled)==1,"*",""),
                 notecol="black",margins=c(9,11))
invisible(dev.off())
writeLines(rownames(scaled)[fit$rowInd],"reference-order.txt")
