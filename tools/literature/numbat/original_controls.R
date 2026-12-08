# Construct user input controls from the measured release-supplied chromosome 5 tumor data.
a <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(a[1]);out <- file.path(root,"diagnostics")
dir.create(out,showWarnings=FALSE)
suppressPackageStartupMessages(library(numbat))
inputs <- file.path(root,"inputs")
counts <- readRDS(file.path(inputs,"chr5-counts.rds"))
reference <- readRDS(file.path(inputs,"reference.rds"))
alleles <- readRDS(file.path(inputs,"chr5-alleles.rds"))
tab <- function(mat,path) {
    numeric_values <- as.matrix(mat)
    exact <- matrix(sprintf("%.17g",as.vector(numeric_values)),nrow=nrow(mat),dimnames=dimnames(mat))
    data.table::fwrite(data.frame(gene=rownames(mat),exact,check.names=FALSE),path,sep="\t")
}
tab(counts,file.path(out,"counts.tsv.gz"))
tab(reference,file.path(out,"reference.tsv.gz"))
data.table::fwrite(alleles,file.path(out,"alleles.tsv.gz"),sep="\t",na="NA")
counts@x[1] <- counts@x[1]+0.5
saveRDS(counts,file.path(out,"noninteger-counts.rds"))
saveRDS(alleles[c("cell","snp_id")],file.path(out,"missing-allele-columns.rds"))
none <- alleles
none$GT <- ""
saveRDS(none,file.path(out,"unphased.rds"))
none <- alleles
none$cell <- "unmatched-scientific-control"
saveRDS(none,file.path(out,"wrong-cell.rds"))
none <- alleles
none$AD[1] <- none$DP[1]+1L
saveRDS(none,file.path(out,"bad-count.rds"))
