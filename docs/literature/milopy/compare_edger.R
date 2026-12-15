# SPDX-License-Identifier: GPL-3.0-or-later
suppressPackageStartupMessages({library(Matrix);library(edgeR);library(limma)})
args <- commandArgs(trailingOnly=TRUE)
p <- args[1]
cells <- read.delim(file.path(p,"cells.tsv"), check.names=FALSE)
samples <- unique(cells[, c("sample","condition","age")])
rownames(samples) <- samples$sample
samples$condition <- factor(samples$condition, levels=c("control","case"))
for (edition in c("0.0.999","0.1.1")) {
 for (case in c("base-da","contrast")) {
  d <- file.path(p,paste("reference",edition,case,sep="-"))
  ref <- read.delim(file.path(d,"da.tsv"))
  ids <- read.delim(file.path(d,"samples.tsv"))$sample
  counts <- as.matrix(readMM(file.path(d,"counts.mtx")))
  sizes <- colSums(counts)
  keep <- sizes>0
  if (case=="contrast") keep <- keep & ids %in% read.delim(file.path(p,"subset.tsv"))$sample
  ids <- ids[keep]; counts <- counts[,keep,drop=FALSE]; sizes <- sizes[keep]
  ok <- rowSums(counts)>0
  meta <- samples[ids,,drop=FALSE]
  model <- if (case=="contrast") model.matrix(~condition+age+0,meta) else model.matrix(~condition,meta)
  y <- DGEList(counts[ok,,drop=FALSE],lib.size=sizes)
  y <- calcNormFactors(y,method="TMM"); y <- estimateDisp(y,model)
  fit <- glmQLFit(y,model,robust=TRUE)
  tested <- if (case=="contrast") glmQLFTest(fit,contrast=makeContrasts(conditioncase-conditioncontrol,levels=model)) else glmQLFTest(fit,coef=ncol(model))
  actual <- as.data.frame(topTags(tested,n=Inf,sort.by="none"))
  errors <- vapply(colnames(actual),function(col) max(abs(ref[[col]][ok]-actual[[col]])), numeric(1))
  stopifnot(all(is.finite(errors)),max(errors)<1e-8,all(is.na(ref$PValue[!ok])))
  comparison <- data.frame(field=names(errors),max_abs_difference=unname(errors))
  write.table(comparison,file.path(d,"edgeR-independent.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
  message(edition," ",case," max=",max(errors))
 }
}
