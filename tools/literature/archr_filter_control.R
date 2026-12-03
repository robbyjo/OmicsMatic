# ArchR 1.0.3 original filterDoublets on tied, ineligible and missing scores.
# The fixture begins after library QC, with sample sizes 316, 317, 500 and 1.
suppressPackageStartupMessages(library(ArchR))
stopifnot(as.character(packageVersion("ArchR"))=="1.0.3")
sizes <- c(A=316L, B=317L, C=500L, D=1L)
sample <- rep(names(sizes), sizes)
i <- sequence(sizes)
id <- paste0(sample,"#",i)
meta <- data.frame(Sample=sample,nFrags=5000L,TSSEnrichment=6,
    DoubletEnrichment=ifelse(i==1,NA_real_,ifelse(i==2,-1,ifelse(i<=8,10,0.5))),
    DoubletScore=ifelse(i==3,NA_real_,-Inf),row.names=id)
p <- new("ArchRProject")
p@cellColData <- S4Vectors::DataFrame(meta)
write.table(data.frame(cell=id,meta), "edge-cells.tsv", sep="\t",row.names=FALSE,quote=FALSE)
for (ratio in c(1,2)) {
    result <- filterDoublets(p,filterRatio=ratio)
    writeLines(getCellNames(result),paste0("edge-",ratio,".txt"))
}
