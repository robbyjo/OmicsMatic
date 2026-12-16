# Compare original BMMC5 study functions on synthetic prepared matrices.
stopifnot(as.character(packageVersion("SCENT")) == "1.0.0")
library(Matrix)
library(SCENT)
for (i in c(500,2500,25000)) {
    source(paste0("reference-",i,".R"))
    assign(paste0("study",i),SCENT_algorithm.modified)
}
md <- read.delim("cells.tsv")
md$log.nUMI <- log(md$nUMI)
md$percent.mito <- md$nMito/md$nUMI
rna <- as.matrix(read.delim("rna.tsv",row.names=1))
atac <- as.matrix(read.delim("atac.tsv",row.names=1))
atac[atac > 0] <- 1
pairs <- read.delim("pairs.tsv")
out <- list()
set.seed(439)
for (i in 1:3) {
    group <- pairs$cell_type[i]
    x <- md[md$cell_type==group,]
    obj <- CreateSCENTObj(
        rna=as(Matrix(rna[1:2,x$cell],sparse=TRUE),"dgCMatrix"),
        atac=as(Matrix(atac[,x$cell],sparse=TRUE),"dgCMatrix"),
        meta.data=x,
        peak.info=pairs[i,c("gene","peak"),drop=FALSE],
        covariates=c("log.nUMI","percent.mito"),
        celltypes="cell_type"
    )
    fit <- study500(obj)@SCENT.result
    if (fit$boot_basic_p < 0.05) fit <- study2500(obj)@SCENT.result
    if (fit$boot_basic_p < 0.01) fit <- study25000(obj)@SCENT.result
    out[[i]] <- cbind(cell_type=group,fit)
}
tab <- do.call(rbind,out)
tab$signed_log10 <- -log10(tab$boot_basic_p)*ifelse(tab$beta < 0,-1,1)
tab$FDR <- ave(tab$boot_basic_p,tab$cell_type,FUN=function(x) p.adjust(x,"BH"))
options(digits=17)
write.table(tab,"expected.tsv",sep="\t",quote=FALSE,row.names=FALSE)
