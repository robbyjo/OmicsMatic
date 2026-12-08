# Compare actual released Supplementary Tables 2/3/5 and the sources underlying Figs 1/2.
args=commandArgs(trailingOnly=TRUE);setwd(normalizePath(args[1]))
suppressPackageStartupMessages({library(data.table);library(readxl);library(jsonlite)})
tab=function(n,sheet,skip=0) as.data.table(read_excel(paste0("refs/paper-file-",n,".xlsx"),sheet=sheet,skip=skip))
d=fread("analysis/profiles.tsv");qs=tab(4,2,2);s3=tab(5,1,3);fb=tab(12,1);fc=tab(12,2)
tag="NicheNet complete optimized model";fb=fb[gsub("[[:space:]]+"," ",model)==tag];fc=fc[gsub("[[:space:]]+"," ",model)==tag]
records=list();measures=c("auroc","aupr","aupr_corrected","pearson");m=readRDS("refs/ligand_target_matrix.rds")
x=readRDS("refs/expression_settings.rds")
stopifnot(nrow(s3)==111,nrow(fb)==111,nrow(fc)==111)
for(n in d[profile!="HNSCC",profile]){
    z=d[profile==n];a=fread(file.path("analysis",n,"original-activities.tsv"));s=s3[setting_id==z$paper_id]
    true=a[test_ligand==z$known_ligand];stopifnot(nrow(s)==1,nrow(true)==1)
    diffs=sapply(measures,function(k)true[[k]]-s[[k]])
    annot=qs[setting_id==z$paper_id]; de=x[[n]]$diffexp;de=de[!duplicated(de$gene),]
    hits=with(de,abs(lfc)>=1&qval<=.1)
    true_rank=rank(-a$pearson,ties.method="average")[match(z$known_ligand,a$test_ligand)]
    true_auroc=1-(true_rank-1)/(nrow(a)-1)
    observed=fc[setting==z$source_id,auroc];paper_target=fb[setting==z$source_id,auroc]
    stopifnot(length(observed)==1,length(paper_target)==1)
    # Native ROC must integrate whole score ties as a group. Quantify the actual tied values per original case.
    genes=union(readLines(file.path("analysis",n,"geneset")),readLines(file.path("analysis",n,"background")))
    sc=m[genes,z$known_ligand];tied=sum(duplicated(sc))
    records[[n]]=list(public_setting=z$paper_id,source_record=z$source_id,known_ligand=z$known_ligand,measured_genes=nrow(de),
       source_positives=sum(hits),published_genes=annot$nr_allgenes,published_positives=annot$nr_degenes,modeled_genes=z$n_genes,
       repeated_known_ligand_prediction_values=tied,candidates=nrow(a),known_ligand_rank=true_rank,rank_auc=true_auroc,paper_rank_auc=observed,
       publication_target_auroc=paper_target,recomputed_target_auroc=true$auroc,
       target_metric_differences=as.list(diffs),both_published_target_auc_tables_agree=abs(s$auroc-paper_target)<1e-12)
}
case="analysis/HNSCC";a=fread(file.path(case,"original-activities.tsv"));s=tab(7,1,3);join=merge(a,s,by="test_ligand")
stopifnot(nrow(join)==131,!anyDuplicated(join$test_ligand))
err=sapply(measures,function(k)max(abs(join[[paste0(k,".x")]]-join[[paste0(k,".y")]])))
fa=tab(13,1);fa_error=max(abs(fa$Pearson-a$pearson[match(fa$ligand,a$test_ligand)]))
figure=as.matrix(fread(file.path(case,"original-figure-weights.tsv")),rownames="target")
f=as.matrix(tab(13,2),rownames="ligand");shared=intersect(colnames(figure),rownames(f))
stopifnot(setequal(rownames(figure),colnames(f)))
figerr=max(abs(t(figure[colnames(f),shared])-f[shared,,drop=FALSE]))
extra=setdiff(rownames(f),shared);all_zero=all(f[extra,,drop=FALSE]==0)
observed=as.matrix(fread(file.path(case,"observed-means.tsv")),rownames="tumor_id")
pub=as.matrix(tab(13,3),rownames="tumor_id")
stopifnot(setequal(colnames(pub),colnames(observed)),setequal(rownames(pub),rownames(observed)))
expression_error=max(abs(pub-observed[rownames(pub),colnames(pub)]))
stopifnot(max(err)<1e-12,fa_error<1e-12,figerr<1e-12,all_zero,expression_error<1e-12)
report=list(status="PASS_WITH_PUBLISHED_BENCHMARK_DIFFERENCES",paper="10.1038/s41592-019-0667-5",published_settings=111,
     published_model_label=tag,compared_noninfectious_conditions=length(records),known_ligand_profiles=records,
     hnscc=list(cells=as.list(fread(file.path(case,"cohort.tsv"))),tested_ligands=nrow(s),four_table_S5_metrics=nrow(s)*length(measures),
                max_table_S5_differences=as.list(err),figure2a=nrow(fa),figure2a_max_error=fa_error,
                plotted_weight_cells=length(f),recovered_weight_cells=length(shared)*ncol(f),shared_weight_error=figerr,
                omitted_all_zero_display_rows=length(extra),omitted_cells=length(extra)*ncol(f),omitted_all_zero=all_zero,
                measured_tumor_gene_means=length(pub),measured_mean_max_error=expression_error))
writeLines(toJSON(report,pretty=TRUE,auto_unbox=TRUE,digits=16),"REVIEW-PUBLISHED.json")
