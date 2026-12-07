# Export the actual inputs and unrounded fitted uncertainty after an independent upstream fit.
# Arguments mirror the archived source and are never run by the user-facing adapter.
a <- commandArgs(TRUE)
stopifnot(length(a)==10L)
library(SAIGE)
library(data.table)
library(Matrix)
options(digits=17)
d <- normalizePath(a[1],mustWork=FALSE);dir.create(d,recursive=TRUE,showWarnings=FALSE)
write_tsv <- function(x,n) write.table(x,file.path(d,n),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
capture_fit <- function(e) {
    keys <- as.character(rownames(e$G_reordered));stopifnot(length(keys)==length(e$y_vec))
    mat <- as.matrix(e$G_reordered)
    write_tsv(data.frame(sample_id=keys,mat,check.names=FALSE),"genotypes.tsv")
    write_tsv(data.frame(variant=e$variant,annotation=e$anno_vec,flipped=e$is_flipped_vec),"variants.tsv")
    if (a[4]=="binary") {
        ii<-match(keys,e$modglmm$sampleID)
        write_tsv(data.frame(sample_id=keys,phenotype=e$modglmm$y[ii],mu=e$modglmm$fitted.values[ii],offset=e$modglmm$linear.predictors[ii]-e$modglmm$coefficients[1]),"null.tsv")
    } else write_tsv(data.frame(sample_id=keys,residual=e$y_vec),"null.tsv")
    write_tsv(data.frame(variant=e$variant,PEV=e$PEV,BETA=e$beta_alt),"unrounded.tsv")
}
trace("run_RareEffect",exit=quote(capture_fit(environment())),where=asNamespace("SAIGE"),print=FALSE)
SAIGE::run_RareEffect(rdaFile=a[2],chrom=a[3],geneName=a[5],groupFile=a[6],traitType=a[4],bedFile=paste0(a[7],".bed"),bimFile=paste0(a[7],".bim"),famFile=paste0(a[7],".fam"),macThreshold=as.integer(a[8]),collapseLoF=as.logical(a[9]),collapsemis=FALSE,collapsesyn=FALSE,apply_AR=as.logical(a[10]),outputPrefix=file.path(d,"result"))
