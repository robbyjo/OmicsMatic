# Run with the pinned scds Rscript. Data directory contains the two published benchmark RDS files.
suppressPackageStartupMessages(library(SingleCellExperiment))
suppressPackageStartupMessages(library(scds))
args <- commandArgs(trailingOnly=TRUE)
data.path <- normalizePath(args[[1]])
work <- normalizePath(args[[2]])
label <- args[[3]]
options(digits=17)
if (label=="chcl") {
    data(sce_chcl,package="scds")
    sce <- sce_chcl
    truth <- tolower(as.character(sce$doublet_true_labels))
} else {
    x <- readRDS(file.path(data.path,paste0(label,".rds")))
    sce <- SingleCellExperiment(assays=list(counts=x[[1]]))
    truth <- as.character(x[[2]])
    stopifnot(length(unique(sub(".*-","",colnames(sce))))==1)
}
dest <- file.path(work,label)
stopifnot(dir.create(dest))
Matrix::writeMM(counts(sce),file.path(dest,"matrix.mtx"))
writeLines(rownames(sce),file.path(dest,"features.tsv"))
writeLines(colnames(sce),file.path(dest,"barcodes.tsv"))
write.table(data.frame(cell=colnames(sce),truth=truth), file.path(dest,"truth.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
run <- function(mode, top, bin, rounds, ratio, estimate, name) {
    set.seed(73)
    fit <- switch(mode,
       cxds=scds::cxds(sce,ntop=top,binThresh=bin,estNdbl=estimate),
       bcds=scds::bcds(sce,ntop=top,srat=ratio,nmax=rounds,estNdbl=estimate),
       hybrid=scds::cxds_bcds_hybrid(sce,cxdsArgs=list(ntop=top,binThresh=bin),
                       bcdsArgs=list(ntop=top,srat=ratio,nmax=rounds),estNdbl=estimate))
    tab <- data.frame(cell=colnames(sce))
    for(m in c("cxds","bcds","hybrid")) {
        v <- colData(fit)[[paste0(m,"_score")]]
        if(!is.null(v)) tab[[m]] <- as.numeric(v)
    }
    if(estimate) tab$doublet <- colData(fit)[[paste0(mode,"_call")]]
    write.table(tab,file.path(dest,paste0(name,".tsv")),row.names=FALSE,quote=FALSE,sep="\t")
    if(estimate) write.table(metadata(fit)[[mode]]$ndbl,file.path(dest,paste0(name,"-thresholds.tsv")),sep="\t",quote=FALSE)
}
run("hybrid",500,0,"tune",1,TRUE,"default")
if (label=="chcl") {
    run("cxds",64,1,"tune",1,TRUE,"cx-est")
    run("bcds",64,0,8,0.75,TRUE,"fixed")
}
