# Re-run the measured Griffith human reference RNA benchmark from its archived five-table inputs.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
source_dir <- normalizePath(args[1],mustWork=TRUE)
dest <- args[2]
stopifnot(dir.create(dest,recursive=FALSE))
suppressPackageStartupMessages(library(ballgown))
ids <- c(paste0("UHR_Rep",1:3),paste0("HBR_Rep",1:3))
type <- c(rep("UHR",3),rep("HBR",3))
pheno <- data.frame(ids,type,path=file.path(source_dir,ids))
bg <- ballgown::ballgown(samples=pheno$path,pData=pheno,verbose=FALSE)
options(digits=17)
write_tsv <- function(data,name) write.table(data,file.path(dest,name),quote=FALSE,row.names=FALSE,sep="\t",na="NA")
write_tsv(data.frame(sample=ids,directory=pheno$path),"samples.tsv")
write_tsv(data.frame(sample=ids,type=type),"phenotypes.tsv")
measures <- list(gene="FPKM",transcript=c("FPKM","cov"),exon=c("rcount","ucount","mrcount","cov","cov_sd","mcov","mcov_sd"),intron=c("rcount","ucount","mrcount"))
for (feature in names(measures)) for (measure in measures[[feature]]) {
    values <- switch(feature,gene=gexpr(bg),transcript=texpr(bg,measure),exon=eexpr(bg,measure),intron=iexpr(bg,measure))
    colnames(values) <- ids
    write_tsv(data.frame(feature_id=rownames(values),values,check.names=FALSE),paste0(feature,"-",measure,".tsv"))
}
# The workshop retained transcripts with sample variance >1; rowVars is the sample variance, divisor n-1.
rowVars <- function(x) apply(as.matrix(x),1,stats::var)
bg_filt <- subset(bg,"rowVars(texpr(bg)) > 1",genomesubset=TRUE)
for (feature in c("gene","transcript")) for (filtered in c(FALSE,TRUE)) {
    obj <- if (filtered) bg_filt else bg
    test <- stattest(obj,feature=feature,covariate="type",getFC=TRUE,meas="FPKM")
    suffix <- if (filtered) "_filtered" else ""
    write_tsv(test,paste0("UHR_vs_HBR_",feature,"_results",suffix,".tsv"))
    if (filtered) write_tsv(subset(test,pval<0.05),paste0("UHR_vs_HBR_",feature,"_results_sig.tsv"))
}
writeLines(as.character(packageVersion("ballgown")),file.path(dest,"version.txt"))
