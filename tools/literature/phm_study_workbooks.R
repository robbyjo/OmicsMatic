# Export the first-party published forest tables at double precision and independent R BH values.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1) stop("Supply a private directory containing the two public source workbooks")
setwd(args[1])
library(readxl)
a <- as.data.frame(read_excel("41586_2024_8189_MOESM8_ESM.xls", sheet="Source Data Figure 5a"))
b <- as.data.frame(read_excel("41586_2025_8771_MOESM3_ESM.xlsx", sheet="ST8", skip=2))
b <- b[!is.na(b$logOR),]
stopifnot(nrow(a)==240, nrow(b)==150)
for (study in c("R021","R035")) {
    t <- if(study=="R021") a else b
    out <- data.frame(trait=t$Study,cell_type=t$Celltype,log_or=t$logOR,p_value=t$Pvalue,reported_fdr=t$FDR)
    out$r_bh <- ave(out$p_value,out$trait,FUN=function(p) p.adjust(p, method="BH"))
    if(study=="R021") out$tissue <- sub("^.*_", "", out$cell_type)
    if(study=="R035") out$reported_significant <- t$significant
    write.table(out,paste0(study,".tsv"),row.names=FALSE,quote=FALSE,sep="\t")
}
