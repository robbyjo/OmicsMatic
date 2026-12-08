# Apply the public, unmodified Bioconductor-era NicheNet v2.2.0 implementation
# to genuine deposited receiver contrasts and candidate lists, conditional on two backgrounds.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 1:2)
legacy <- length(args)==2 && args[2]=="v1"
prefix <- if (legacy) "v1-" else ""
stage <- normalizePath(args[1]); root <- file.path(stage, "analysis")
library(nichenetr)
library(data.table)
stopifnot(as.character(packageVersion("nichenetr")) == "2.2.0")
if (legacy) {
  model <- readRDS(file.path(stage,"refs","ligand_target_matrix.rds"))
  tg <- unname(convert_human_to_mouse_symbols(rownames(model),version=1))
  lg <- unname(convert_human_to_mouse_symbols(colnames(model),version=1))
  stopifnot(!anyDuplicated(tg[!is.na(tg)]), !anyDuplicated(lg[!is.na(lg)]))
  model <- model[!is.na(tg),!is.na(lg),drop=FALSE]
  dimnames(model) <- list(tg[!is.na(tg)],lg[!is.na(lg)])
} else {
  model <- readRDS(file.path(stage, "refs", "ligand_target_matrix_nsga2r_final_mouse.rds"))
}
network <- readRDS(file.path(stage, "refs", "lr_network_mouse_21122021.rds"))
read_list <- function(d, name) unique(readLines(file.path(d, paste0(name, ".txt"))))
panels <- c("F2h","ED4k","ED4l","ED4s")
ligands <- unique(unlist(lapply(file.path(root,panels), read_list, name="ligands"),use.names=FALSE))
focus <- model[,intersect(ligands,colnames(model)),drop=FALSE]
# %.17g retains exact binary64 round trips in the Java predictor matrix.
dest <- gzfile(file.path(root,paste0(prefix,"model.tsv.gz")),"wt")
writeLines(paste(c("target",colnames(focus)),collapse="\t"),dest)
for (j in seq_len(nrow(focus))) {
  writeLines(paste(c(rownames(focus)[j],sprintf("%.17g",focus[j,])),collapse="\t"),dest)
}
close(dest)
if (!legacy) fwrite(unique(as.data.table(network)[,.(from,to)]), file.path(root,"lr.tsv"),sep="\t")
for (panel in panels){
  d <- file.path(root,panel)
  ligands <- intersect(read_list(d,"ligands"),colnames(model))
  for (design in c("tested","sensitivity")){
    bg <- intersect(read_list(d,paste0("background-",design)),rownames(model))
    gs <- intersect(read_list(d,"geneset"),bg)
    out <- predict_ligand_activities(geneset=gs,background_expressed_genes=bg,
          ligand_target_matrix=model,potential_ligands=ligands)
    write.table(out,file.path(d,paste0(prefix,"direct-",design,".tsv")),row.names=FALSE,quote=FALSE,sep="\t")
    writeLines(c(sprintf("geneset\t%d",length(gs)),sprintf("background\t%d",length(bg)),
                 sprintf("ligands\t%d",length(ligands))),file.path(d,paste0(prefix,"design-",design,".tsv")))
  }
  if (legacy) next
  candidates <- unique(network$from[network$from %in% read_list(d,"senders") & network$to %in% read_list(d,"background-sensitivity")])
  writeLines(candidates,file.path(d,"direct-candidates.txt"))
}
