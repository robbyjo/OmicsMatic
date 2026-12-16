# SPDX-License-Identifier: GPL-3.0-or-later
# Direct analysis from raw prepared count and covariate tables.
stopifnot(as.character(packageVersion("nebula")) == "1.5.3")
suppressPackageStartupMessages(library(Matrix))
invisible(Sys.setlocale("LC_COLLATE","C"))
a <- commandArgs(TRUE)
meta <- read.delim(a[1], stringsAsFactors=FALSE)
mat <- as.matrix(read.delim(a[2], row.names=1, check.names=FALSE))
case <- a[3]
fraction <- as.numeric(a[4])
stopifnot(identical(colnames(mat), meta$barcodekey), !is.unsorted(meta$Channel))
passes <- function(group) {
    use <- meta$Condition == group
    rowSums(mat[,use,drop=FALSE] > 0) >= floor(0.2*sum(use))
}
included <- passes(case) | passes("CON")
keep <- as.numeric(table(meta$Channel)[meta$Channel]) >= 30
mat <- mat[included,keep,drop=FALSE]
meta <- meta[keep,]
meta$Race <- factor(meta$Race)
meta$Sex <- factor(meta$Sex)
meta$Condition <- factor(meta$Condition)
X <- model.matrix(~AgeDeath+Sex+Race+PMI+RIN+Condition, data=meta)
size <- fraction * meta$nCount_RNA + (1-fraction) * meta$nFeature_RNA
set.seed(45)
fit <- nebula::nebula(as(mat, "dgCMatrix"), meta$Channel, pred=X, offset=size,
                     model="NBGMM", kappa=800, cutoff_cell=20, ncore=1)
tab <- fit$summary
target <- paste0("Condition",case)
tab$padj <- p.adjust(tab[[paste0("p_",target)]], "BH")
tab$significant <- tab$padj < 0.1 & abs(tab[[paste0("logFC_",target)]]) > log2(1.2)
tab <- cbind(tab,fit$overdispersion,convergence=fit$convergence,algorithm=fit$algorithm)
write.table(tab,a[5],sep="\t",quote=FALSE,row.names=FALSE)
