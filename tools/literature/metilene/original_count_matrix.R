# Extract observed, unsmoothed methylation ratios from a published paired human WGBS cohort.
suppressPackageStartupMessages(library(SummarizedExperiment))
suppressPackageStartupMessages(library(GenomicRanges))
args <- commandArgs(trailingOnly=TRUE)
work <- normalizePath(args[1])
load(file.path(work,"human","BS.cancer.ex.rda"))
x <- BS.cancer.ex
a <- as.list(slot(slot(x,"assays"),"data"))
stopifnot(all(c("M","Cov") %in% names(a)))
gr <- slot(x,"rowRanges")
sampledata <- as.data.frame(slot(x,"colData"))
stopifnot(identical(as.character(sampledata$Type),rep(c("cancer","normal"),each=3)))
rows <- which(as.character(seqnames(gr))=="chr22")
rows <- rows[order(start(gr)[rows])]
cov <- a[["Cov"]][rows,,drop=FALSE]; m <- a[["M"]][rows,,drop=FALSE]
pos <- start(gr)[rows]
stopifnot(!anyDuplicated(pos),all(m<=cov),all(m>=0))
groups <- c(paste0("tumor_C",1:3),paste0("normal_N",1:3))
ratio <- m/cov
colnames(ratio) <- groups
dir <- file.path(work,"human")
choose <- function(mask,n) head(which(mask), n)
complete <- choose(rowSums(cov>0)==6,24000)
observed <- choose(rowSums(cov[,1:3]>0)>=2 & rowSums(cov[,4:6]>0)>=2,8000)
writeSet <- function(indices,name) {
    dat <- data.frame(chr="chr22",pos=pos[indices],ratio[indices,,drop=FALSE],check.names=FALSE)
    write.table(dat,file.path(dir,paste0(name,".tsv")),sep="\t",quote=FALSE,na="NA",row.names=FALSE)
    bins <- unique(floor((pos[indices]-1)/2000)*2000)
    regions <- data.frame(chr="chr22",start=as.integer(bins),end=as.integer(bins+2000))
    write.table(regions,file.path(dir,paste0(name,".bed")),sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
}
writeSet(complete,"complete");writeSet(complete[seq_len(min(1500,length(complete)))],"small")
writeSet(observed,"missing")
dir.create(file.path(dir,"sample-calls"),showWarnings=FALSE)
for(i in 1:6){
    sites <- observed[cov[observed,i]>0]
    bed <- data.frame(chr="chr22",start=pos[sites]-1,end=pos[sites],fraction=ratio[sites,i])
    write.table(bed,file.path(dir,"sample-calls",paste0(groups[i],".bedGraph")),sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE)
}
summary <- data.frame(all_original_rows=length(gr),chr22_loci=length(rows),complete_sites=length(complete),small_n=1500,
                        missing_panel_sites=length(observed),missing_cells=sum(!is.finite(ratio[observed,,drop=FALSE])))
write.table(summary,file.path(dir,"source-summary.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
cat("Qualified public CpG counts",length(complete),length(observed),"\n")
