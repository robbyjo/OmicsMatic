# Rebuild published noninfectious expression contrasts and the observational HNSCC panel.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1)
root <- normalizePath(args[1]);setwd(root)
.libPaths(c(file.path(root,"rlib"),.libPaths()))
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(tibble);library(purrr);library(magrittr);library(data.table)})
for(f in c("utils","supporting_functions","evaluate_model_target_prediction","evaluate_model_ligand_prediction","application_prediction")) source(paste0("refs/historical-R_",f,".R"))
m <- readRDS("refs/ligand_target_matrix.rds")
settings <- readRDS("refs/expression_settings.rds")
stopifnot(length(settings)==111L,!anyDuplicated(rownames(m)),!anyDuplicated(colnames(m)))
all_ligands <- unname(unique(unlist(lapply(settings,function(x)x$from))))
stopifnot(length(all_ligands)==51,all(all_ligands %in% colnames(m)))
cases <- c(bmp4_tgfb="GSE18648-BMP4",tgfb_bmp4="GSE18648-TGFB1",
    GSE26656_WNT1_A375="GSE26656-WNT1(1)",GSE26656_WNT1_M24met="GSE26656-WNT1(2)",
    GSE14256_PDGFB_timeseries="GSE14256-PDGFB",GSE14256_FGF2_timeseries="GSE14256-FGF2",
    GSE10315_BMP2_timeseries="GSE10315-BMP2",GSE10315_TGFB3_timeseries="GSE10315-TGFB3",
    GSE29316_SHH="GSE29316-SHH",GSE42565_SHH="GSE42565-SHH",GSE4936_SHH="GSE4936-SHH",
    GSE27455_WNT3A="GSE27455-WNT3A",GSE9169_BDNF_1_timeseries="GSE9169-BDNF(1)",GSE9169_BDNF_2_timeseries="GSE9169-BDNF(2)")
make_profile <- function(id, positive, background, ligands, truth=NA_character_, paper_id=NA_character_, internal=NA_character_,top=5L){
 path=file.path("analysis",id);dir.create(path,showWarnings=FALSE)
 positive=intersect(positive,rownames(m));background=intersect(background,rownames(m))
 writeLines(positive,file.path(path,"geneset"));writeLines(background,file.path(path,"background"));writeLines(ligands,file.path(path,"ligands"))
 source <- suppressWarnings(predict_ligand_activities(positive,background,m,ligands))
 universe=union(positive,background)
 source$aupr_corrected=source$aupr-length(positive)/length(universe)
 source$rank=rank(-source$pearson,ties.method="min")
 source=source[order(source$rank),]
 fwrite(source,file.path(path,"original-activities.tsv"),sep="\t",na="NA")
 best=source$test_ligand[source$rank<=top]
 links=bind_rows(lapply(best,get_weighted_ligand_target_links,geneset=positive,ligand_target_matrix=m,n=250))
 fwrite(links,file.path(path,"original-target-links.tsv"),sep="\t",na="NA")
 data.table(profile=id,paper_id=paper_id,source_id=internal,known_ligand=truth,n_genes=length(universe),n_positive=length(positive),n_ligands=length(ligands),top_ligands=top)
}
df=parallel::mclapply(names(cases),function(name){
 x=convert_expression_settings_evaluation(settings[[name]])
 make_profile(name,names(x$response)[x$response],names(x$response),all_ligands,unname(x$from),unname(cases[[name]]),x$name)
},mc.cores=3,mc.preschedule=FALSE)
stopifnot(!any(vapply(df,inherits,logical(1),"try-error")))
h=readRDS("refs/hnscc_expression.rds"); e=h$expression;i=h$sample_info
omit=c("HN10","HN","HN12","HN13","HN24","HN7","HN8","HN23")
base=!is.na(i[["Lymph node"]]) & i[["Lymph node"]]==0 & !i$tumor %in% omit
caf=i$cell[which(base & i[["non-cancer cell type"]]=="CAF")]
malignant=i$cell[which(base & i[["classified  as cancer cell"]]==1)]
# Match Puram's transformation and equal cell weights with bounded column batches.
expressed <- function(ids){
 chunks=split(seq_len(ncol(e)),ceiling(seq_len(ncol(e))/256))
 sc=unlist(lapply(chunks,function(ii)log2(colMeans(10*(2^e[ids,ii,drop=FALSE]-1))+1)),use.names=FALSE)
 colnames(e)[sc>=4]
}
sender=expressed(caf);receiver=expressed(malignant)
lr=readRDS("refs/lr_network.rds");weighted=readRDS("refs/weighted_networks.rds")$lr_sig
pstmt=readLines("refs/pemt_signature.txt"); receptors=intersect(unique(lr$to),receiver)
network=lr[lr$from %in% sender & lr$to %in% receptors,]
ligands=unique(network$from)
cohort=make_profile("HNSCC",pstmt,receiver,ligands,top=20L)
path="analysis/HNSCC"
writeLines(receptors,file.path(path,"receptors")); fwrite(unique(lr[,c("from","to")]),file.path(path,"lr-network.tsv"),sep="\t")
pairs=inner_join(as_tibble(unique(network[,c("from","to")])),as_tibble(weighted),by=c("from","to"))
fwrite(pairs,file.path(path,"weighted-lr.tsv"),sep="\t")
z=fread(file.path(path,"original-activities.tsv"));best=z[rank<=20,test_ligand]
fwrite(pairs[pairs$from %in% best,],file.path(path,"original-receptor-links.tsv"),sep="\t")
links=fread(file.path(path,"original-target-links.tsv"));fig=prepare_ligand_target_visualization(links,m,cutoff=.25)
fwrite(as.data.table(fig,keep.rownames="target"),file.path(path,"original-figure-weights.tsv"),sep="\t")
published_expr=readxl::read_excel("refs/paper-file-13.xlsx",sheet="panel_c_target_expression")
actual_terms=setdiff(names(published_expr),"tumor_id")
avg=t(sapply(published_expr$tumor_id,function(t)colMeans(e[intersect(malignant,i$cell[i$tumor==t]),actual_terms,drop=FALSE])))
fwrite(data.table(tumor_id=published_expr$tumor_id,avg),file.path(path,"observed-means.tsv"),sep="\t")
fwrite(data.table(sender_cells=length(caf),receiver_cells=length(malignant),tumors=length(unique(i$tumor[i$cell%in%c(caf,malignant)])),
    sender_genes=length(sender),receiver_genes=length(receiver)),file.path(path,"cohort.tsv"),sep="\t")
fwrite(rbindlist(c(df,list(cohort))),"analysis/profiles.tsv",sep="\t",na="NA")
for(key in c("benchmark","hnscc")){
 cols=if(key=="benchmark")all_ligands else ligands
 sub_model=as.data.table(m[,cols,drop=FALSE],keep.rownames="target")
 fwrite(sub_model,file.path("analysis",paste0("model-",key,".tsv.gz")),sep="\t",compress="gzip",nThread=2)
}
