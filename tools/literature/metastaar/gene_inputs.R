# Convert public Phase 3 coding SNPs to GDS and prepare synthetic null traits.
suppressPackageStartupMessages(library(SeqArray))
args <- commandArgs(TRUE); setwd(normalizePath(args[1]))
sources <- jsonlite::read_json("gene-sources.json")
put <- function(x,p) write.table(x,p,row.names=FALSE,quote=FALSE,sep="\t")
for (gene in names(sources)) {
    source <- sources[[gene]]
    gds <- paste0(gene,".gds")
    seqVCF2GDS(paste0(gene,".vcf.gz"),gds,fmt.import=character(),info.import=character(),verbose=FALSE)
    f <- seqOpen(gds)
    ids <- as.character(seqGetData(f,"sample.id"))
    stopifnot(length(ids)==2504,source$variants==length(seqGetData(f,"position")))
    sets <- data.frame(set=gene,chr=source$chr,pos=seqGetData(f,"position"),ref=seqGetData(f,"$ref"),alt=seqGetData(f,"$alt"))
    put(sets,paste0(gene,"-set.tsv"))
    seqClose(f)
    if (gene=="MSH6") {
        set.seed(829); grp <- sample(rep(1:3,length.out=length(ids)))
        y <- rbinom(length(ids),1,0.1);x <- rnorm(length(ids))
        for(k in 1:3) put(data.frame(sample=ids[grp==k],phenotype=y[grp==k],x=x[grp==k]),paste0("C",k,".tsv"))
    }
    if (gene=="GNAS") {
        set.seed(127);put(data.frame(sample=ids,phenotype=rnorm(length(ids))),"null127.tsv")
    }
}
