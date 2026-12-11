# Compare the project k-means workflow with the same operations directly on the released study object.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L,!dir.exists(args[2]))
dir.create(args[2],recursive=TRUE)
suppressPackageStartupMessages(library(imcRtools))
options(digits=17)
spe <- readRDS(args[1])
spe <- spe[, as.character(spe$ID) %in% c("P007_9","P016_8")]
stopifnot(ncol(spe)==5860)
neigh <- aggregateNeighbors(spe,colPairName="delaunay_interaction_graph",aggregate_by="metadata",
                            count_by="celltype_level2",proportions=TRUE)
set.seed(220705)
z <- as.matrix(neigh$aggregatedNeighbors)
k <- kmeans(z,centers=10,nstart=100,iter.max=1000)
write.table(data.frame(cell_id=colnames(neigh),cluster=unname(k$cluster)),
    file.path(args[2],"clusters.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(cluster=seq_len(nrow(k$centers)),k$centers,check.names=FALSE),
    file.path(args[2],"centers.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
