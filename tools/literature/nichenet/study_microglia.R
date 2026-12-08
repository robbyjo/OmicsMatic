# Separate Figure 2h sensitivity using the verified, single MGI symbol alias Ccn1/Cyr61.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
stage <- normalizePath(args[1])
d <- file.path(stage,"analysis","F2h-focus");dir.create(d,showWarnings=FALSE)
library(nichenetr)
stopifnot(as.character(packageVersion("nichenetr"))=="2.2.0")
p <- file.path(stage,"analysis","F2h")
de <- read.delim(file.path(p,"de.tsv"))
prior <- readRDS(file.path(stage,"refs","ligand_target_matrix.rds"))
tg <- unname(convert_human_to_mouse_symbols(rownames(prior),version=1))
lg <- unname(convert_human_to_mouse_symbols(colnames(prior),version=1))
stopifnot(!anyDuplicated(tg[!is.na(tg)]),!anyDuplicated(lg[!is.na(lg)]))
prior <- prior[!is.na(tg),!is.na(lg),drop=FALSE]
dimnames(prior) <- list(tg[!is.na(tg)],lg[!is.na(lg)])
observed <- readLines(file.path(p,"ligands.txt"))
legacy <- ifelse(observed=="Ccn1","Cyr61",observed)
stopifnot(all(legacy %in% colnames(prior)), length(legacy)==8)
writeLines(legacy,file.path(d,"ligands.txt"))
m <- prior[,legacy,drop=FALSE];dest=gzfile(file.path(d,"model.tsv.gz"),"wt")
writeLines(paste(c("target",colnames(m)),collapse="\t"),dest)
for(j in seq_len(nrow(m)))writeLines(paste(c(rownames(m)[j],sprintf("%.17g",m[j,])),collapse="\t"),dest)
close(dest)
bg <- intersect(readLines(file.path(p,"background-tested.txt")),rownames(prior))
writeLines(bg,file.path(d,"background.txt"))
for(cut in c(0,.25)){
  label=if(cut==0)"positive" else "above-quarter"
  genes <- intersect(de$gene[which(de$pvals_adj<=.05 & de$logfoldchanges>cut)],bg)
  writeLines(genes,file.path(d,paste0(label,".txt")))
  out <- predict_ligand_activities(geneset=genes,background_expressed_genes=bg,
             ligand_target_matrix=prior,potential_ligands=legacy)
  write.table(out,file.path(d,paste0(label,"-direct.tsv")),sep="\t",quote=FALSE,row.names=FALSE)
}
