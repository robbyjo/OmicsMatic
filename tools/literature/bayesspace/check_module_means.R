# Exercise native sample-weighted module summaries on public spots and independent R arithmetic.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4)
suppressPackageStartupMessages(library(SingleCellExperiment))
sce <- readRDS(args[1])
fit <- readRDS(args[2])
stopifnot(identical(fit$spot,colnames(sce)))
genes <- list(module1=c("LAMC3","PFKFB2","RERGL"),module2=c("FNBP1L","MYO16","XKR4"))
scores <- do.call(rbind,lapply(names(genes),function(m) {
    Y <- log1p(as.matrix(counts(sce)[genes[[m]],,drop=FALSE]))
    z <- unlist(lapply(unique(sce$Sample),function(s) {
        k <- which(sce$Sample==s)
        setNames(prcomp(t(Y[,k,drop=FALSE]),center=TRUE,scale.=FALSE)$x[,1],colnames(sce)[k])
    }))
    data.frame(module=m,barcode=colnames(sce),sample=sce$Sample,cluster=fit$labels$q9,PC1=unname(z[colnames(sce)]))
}))
options(digits=17)
write.table(scores,args[3],sep="\t",row.names=FALSE,quote=FALSE)
dest <- file.path(args[4],"module-result")
status <- system2("java",c("-jar","omicsmatic.jar","bayesspace","--profile","module-means","--input",args[3],"--out",dest))
stopifnot(status==0)
first <- aggregate(PC1~module+cluster+sample,scores,mean)
second <- aggregate(PC1~module+cluster,first,mean)
check <- function(ref,path,keys) {
    out <- read.delim(file.path(dest,"results",path))
    j <- merge(ref,out,by=keys)
    stopifnot(nrow(j)==nrow(ref),nrow(out)==nrow(ref),max(abs(j$PC1-j$mean_PC1))<1e-12)
    max(abs(j$PC1-j$mean_PC1))
}
d1 <- check(first,"sample-means.tsv",c("module","cluster","sample"))
d2 <- check(second,"cluster-means.tsv",c("module","cluster"))
jsonlite::write_json(list(score_rows=nrow(scores),sample_means=nrow(first),cluster_means=nrow(second),
      max_abs_sample_difference=d1,max_abs_cluster_difference=d2),file.path(args[4],"module-qualification.json"),
      auto_unbox=TRUE,pretty=TRUE,digits=17)
