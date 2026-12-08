# Direct independently released matched LDL/CAD RDS, linked from the authors' analysis.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
root <- normalizePath(args[1])
suppressPackageStartupMessages(library(data.table));setDTthreads(2L)
merged <- as.data.table(readRDS(file.path(root,"refs/published-LDL-CAD-merged.RDS")))
ld <- fread(cmd=paste("gzip -dc",shQuote(file.path(root,"intake/ld.tsv.gz"))),showProgress=FALSE)
m <- merge(ld,merged,by.x="SNP",by.y="snp");setorder(m,CHR,BP)
m[, Z1:=beta_hat_1/seb1];m[, Z2:=beta_hat_2/seb2]
stopifnot(!anyDuplicated(m$SNP),all(m$A1=="A"),all(is.finite(m$Z1)),all(is.finite(m$Z2)))
cols <- c("CHR","BP","SNP","L2","Z1","Z2")
fwrite(m[,..cols],file.path(root,"prepared/ldl-cad-deposited.tsv.gz"),sep="\t")
p <- fread(cmd=paste("gzip -dc",shQuote(file.path(root,"prepared/ldl-cad.tsv.gz"))),showProgress=FALSE)
shared <- merge(m,p,by="SNP",suffixes=c("_published","_zenodo"))
fwrite(data.table(deposited=nrow(m),zenodo=nrow(p),shared=nrow(shared),
    source_only=nrow(m)-nrow(shared),zenodo_only=nrow(p)-nrow(shared),
    shared_Z1_difference_above_1e_10=sum(abs(shared$Z1_published-shared$Z1_zenodo)>1e-10),
    shared_Z2_difference_above_1e_10=sum(abs(shared$Z2_published-shared$Z2_zenodo)>1e-10),
    shared_opposite_sign_Z1_within_1e_10=sum(abs(shared$Z1_published+shared$Z1_zenodo)<=1e-10),
    shared_opposite_sign_Z2_within_1e_10=sum(abs(shared$Z2_published+shared$Z2_zenodo)<=1e-10),
    shared_cross_products_within_1e_10=sum(abs(shared$Z1_published*shared$Z2_published-shared$Z1_zenodo*shared$Z2_zenodo)<=1e-10)),
    file.path(root,"prepared/deposited-comparison.tsv"),sep="\t")
