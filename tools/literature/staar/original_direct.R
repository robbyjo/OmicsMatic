# Execute original STAAR on independent public measured-data and author-example inputs.
args <- commandArgs(TRUE);stopifnot(length(args)==3)
root<-normalizePath(args[1]);release<-args[2];name<-args[3]
suppressPackageStartupMessages({library(STAAR);library(Matrix)})
stopifnot(as.character(packageVersion("STAAR"))==release)
plans<-list("geuvadis-gaussian"=c("geuvadis","expression","gaussian","0.12","log_library"),
           "geuvadis-binomial"=c("geuvadis","detected","binomial","0.12","log_library"),
           "geuvadis-all-low-MAC"=c("geuvadis","expression","gaussian","0.05","log_library"),
           "geuvadis-no-annotations"=c("geuvadis","detected","binomial","0.12","log_library"),
           "vignette-unrelated"=c("vignette","quantitative","gaussian","0.05","X1","X2"),
           "pedigree-binomial"=c("pedigree","high_related","binomial","0.05","X1","X2"),
           "pedigree-related"=c("pedigree","related","gaussian","0.05","X1","X2"),
           "vignette-paper-filter"=c("vignette","quantitative","gaussian","0.001","X1","X2"))
if(!name %in% names(plans))stop("Unknown source comparison")
plan<-plans[[name]];input<-file.path(root,"inputs",plan[1]);out<-file.path(root,"direct",release,name)
dir.create(out,showWarnings=FALSE,recursive=TRUE)
read<-function(file)read.delim(file.path(input,paste0(file,".tsv")),check.names=FALSE,stringsAsFactors=FALSE)
ph<-read("samples");g<-read("genotypes");groups<-read("sets");annot<-read("annotations")
stopifnot(identical(ph$sample_id,g$sample_id),identical(names(g)[-1],annot$variant_id))
rownames(ph)<-ph$sample_id;G<-as.matrix(g[,-1,drop=FALSE]);rownames(G)<-g$sample_id
f<-reformulate(plan[-(1:4)],plan[2]);family<-match.fun(plan[3])()
if(startsWith(name,"pedigree-")){
    kin<-read("kinship");stopifnot(identical(kin$sample_id,ph$sample_id),identical(names(kin)[-1],ph$sample_id))
    matrix_k<-as.matrix(kin[,-1,drop=FALSE]);dimnames(matrix_k)<-list(ph$sample_id,ph$sample_id)
    model<-fit_null_glmmkin(fixed=f,data=ph,family=family,kins=forceSymmetric(Matrix(matrix_k,sparse=TRUE)),id="sample_id")
}else model<-fit_null_glm(fixed=f,data=ph,family=family)
saveRDS(model,file.path(out,"null.rds"))
summaries<-list();fits<-list()
keys<-unique(groups[,c("gene","mask"),drop=FALSE])
for(i in seq_len(nrow(keys))){
    match_set<-groups$gene==keys$gene[i] & groups$mask==keys$mask[i];v<-groups$variant_id[match_set]
    m<-G[,v,drop=FALSE];a<-annot[match(v,annot$variant_id),-1,drop=FALSE]
    if(name=="geuvadis-no-annotations")a<-NULL
    sparse<-as(Matrix(m,sparse=TRUE),"dgCMatrix");ans<-STAAR(sparse,model,annotation_phred=a,
        rare_maf_cutoff=as.numeric(plan[4]),rv_num_cutoff=2)
    fits[[i]]<-ans
    summaries[[i]]<-list(gene=keys$gene[i],mask=keys$mask[i],requested=length(v),rare=ans$num_variant,
        cMAC=ans$cMAC,omnibus=ans$results_STAAR_O,ACAT_O=ans$results_ACAT_O)
}
names(fits)<-seq_along(fits)
saveRDS(fits,file.path(out,"sets.rds"))
writeLines(jsonlite::toJSON(list(release=release,profile=name,input=plan[1],trait=plan[2],family=plan[3],cutoff=as.numeric(plan[4]),
    covariates=plan[-(1:4)],samples=nrow(ph),sets=summaries),pretty=TRUE,auto_unbox=TRUE,digits=17),file.path(out,"summary.json"))
