# Invoke the tagged package directly on the full v2 prior without using the OmicsMatic adapter.
a <- commandArgs(TRUE)
r <- normalizePath(a[1]);p <- file.path(r,"input",a[2]);which_rank <- a[3]; n_ligands <- as.integer(a[4]); n_targets <- as.integer(a[5])
out <- a[6];dir.create(out,showWarnings=FALSE,recursive=TRUE)
lib <- file.path(Sys.getenv("HOME"),".local/opt/omicsmatic/nichenet/2.2.0/R-library")
.libPaths(c(lib,.libPaths()))
suppressPackageStartupMessages(library(nichenetr))
stopifnot(as.character(packageVersion("nichenetr"))=="2.2.0")
prior <- readRDS(file.path(r,"refs","ligand_target_matrix_nsga2r_final.rds"))
receptors <- readLines(file.path(p,"receptors.txt"))
lr <- readRDS(file.path(r,"refs","lr_network_human_21122021.rds"))
weighted <- readRDS(file.path(r,"refs","weighted_networks_nsga2r_final.rds"))
ligands <- readLines(file.path(p,"ligands.txt")); pos <- readLines(file.path(p,"geneset.txt")); bg <- readLines(file.path(p,"background.txt"))
activity <- predict_ligand_activities(geneset=pos,background_expressed_genes=bg,ligand_target_matrix=prior,potential_ligands=ligands,single=TRUE)
activity_rank <- rank(-activity[[which_rank]],na.last="keep",ties.method="min")
indices <- order(activity_rank,match(activity$test_ligand,ligands),na.last=TRUE)
selected <- activity$test_ligand[indices]
if(n_ligands) selected <- selected[is.finite(activity_rank[indices]) & activity_rank[indices]<=n_ligands]
target <- dplyr::bind_rows(lapply(selected,function(x)get_weighted_ligand_target_links(x,pos,prior,n=n_targets)))
rec <- get_weighted_ligand_receptor_links(selected,receptors,lr,weighted$lr_sig)
saveRDS(list(activities=activity,selected_ligands=selected,targets=target,receptors=rec),file.path(out,"expected.rds"))
emit <- function(x,name){
 x <- as.data.frame(x)
 for(c in names(x))if(is.double(x[[c]]))x[[c]]<-ifelse(is.na(x[[c]]),"NA",sprintf("%.17g",x[[c]]))
 write.table(x,file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
activity$rank<-activity_rank;emit(activity[indices,],"activities.tsv");emit(target,"target-links.tsv");emit(rec[,c("from","to","weight")],"receptor-links.tsv")
