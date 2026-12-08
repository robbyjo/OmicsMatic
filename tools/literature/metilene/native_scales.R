# Export measured M and Cov directly from the published bisulfite sequencing experiment.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(GenomicRanges))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
load(args[1])
obj <- BS.cancer.ex
assays <- as.list(slot(slot(obj,"assays"),"data"))
gr <- slot(obj,"rowRanges")
columns <- as.data.frame(slot(obj,"colData"))
stopifnot(identical(as.character(columns$Type),rep(c("cancer","normal"),each=3)))
pos <- start(gr)
idx <- which(as.character(seqnames(gr))=="chr22")
idx <- idx[order(pos[idx])]
depth <- assays$Cov[idx,,drop=FALSE]
idx <- head(idx[rowSums(depth[,1:3]>0)>=2 & rowSums(depth[,4:6]>0)>=2],2000)
tall <- assays$Cov[idx,,drop=FALSE]; meth <- assays$M[idx,,drop=FALSE]; pos <- pos[idx]
groups <- rep(c("tumor","normal"),each=3)
ids <- c(paste0("tumor_C",1:3),paste0("normal_N",1:3))
fraction <- meth/tall
stopifnot(all(meth>=0),all(meth<=tall),nrow(fraction)==2000)
dest <- args[2]
dir.create(dest,recursive=FALSE,showWarnings=FALSE)
writeTSV <- function(x,path,headers=FALSE) write.table(x,file.path(dest,path),sep="\t",quote=FALSE,row.names=FALSE,col.names=headers,na="NA")
expected <- data.frame(chrom="chr22",pos=pos,fraction,check.names=FALSE)
colnames(expected)[3:8] <- ids
options(digits=17)
writeTSV(expected,"source-rates.tsv",TRUE)
for (scale in c("counts","percent")) {
    filenames <- paste0(ids,"-",scale,".bedGraph")
    for (s in seq_along(ids)) {
        if (scale=="counts") {
            display <- ifelse(tall[,s]>0,trunc(100*fraction[,s]),0)
            bed <- data.frame(chrom="chr22",start=pos-1L,end=pos,display=display,M=meth[,s],U=tall[,s]-meth[,s])
        } else {
            bed <- data.frame(chrom="chr22",start=pos-1L,end=pos,percent=100*fraction[,s])
        }
        writeTSV(bed,filenames[s])
    }
    writeTSV(data.frame(sample=ids,group=groups,bedgraph=filenames),paste0(scale,".tsv"),TRUE)
}
