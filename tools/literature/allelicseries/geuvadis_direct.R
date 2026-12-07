# Independent direct calls on matched source genotypes and measured expression.
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
root <- args[1]
dest <- args[2]
dir.create(dest,recursive=TRUE,showWarnings=FALSE)
read <- function(name) read.delim(file.path(root,name),check.names=FALSE,stringsAsFactors=FALSE)
ann <- read("annotations.tsv")
geno <- read("genotypes.tsv")
p <- read("phenotypes.tsv")
cov <- read("covariates.tsv")
stopifnot(identical(geno$id,p$id),identical(geno$id,cov$id),identical(ann$id,names(geno)[-1]))
x <- as.matrix(geno[,-1,drop=FALSE])
storage.mode(x) <- "double"
rownames(x) <- geno$id
covs <- as.matrix(cov[,-1,drop=FALSE])
storage.mode(covs) <- "double"
rownames(covs) <- geno$id
write_exact <- function(tab,name) {
    for (key in names(tab)) if (is.numeric(tab[[key]])) tab[[key]] <- sprintf("%.17g",tab[[key]])
    write.table(tab,file.path(dest,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
set.seed(204)
coast <- AllelicSeries::COAST(anno=ann$anno,geno=x,pheno=p$pheno,covar=covs)
write_exact(coast@Pvals,"genotype-pvalues.tsv")
write_exact(coast@Betas,"genotype-betas.tsv")
write_exact(coast@Counts,"genotype-counts.tsv")
set.seed(204)
stats <- AllelicSeries::CalcSumstats(anno=ann$anno,geno=x,pheno=p$pheno,covar=covs)
write_exact(data.frame(id=ann$id,stats$sumstats[,c("anno","beta","se","maf","p")],check.names=FALSE),"sumstats.tsv")
colnames(stats$ld) <- ann$id
write_exact(data.frame(id=ann$id,stats$ld,check.names=FALSE),"ld.tsv")
set.seed(204)
coastss <- AllelicSeries::COASTSS(anno=stats$sumstats$anno,beta=stats$sumstats$beta,se=stats$sumstats$se,
                                  maf=stats$sumstats$maf,ld=stats$ld)
write_exact(coastss@Pvals,"summary-pvalues.tsv")
write_exact(coastss@Betas,"summary-betas.tsv")
saveRDS(list(genotype=coast,statistics=stats,summary=coastss),file.path(dest,"direct.rds"))
