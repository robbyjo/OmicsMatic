# Fit the unmodified published DEXSeq example and the paired, measured airway experiment.
args<-commandArgs(TRUE)
stopifnot(length(args)==2L)
root<-normalizePath(args[1]);mode<-args[2]
suppressPackageStartupMessages(library(DEXSeq));stopifnot(as.character(packageVersion("DEXSeq"))=="1.58.0")
write_tsv<-function(d,path) {
    d<-as.data.frame(d,check.names=FALSE)
    for(k in names(d))if(is.double(d[[k]]))d[[k]]<-ifelse(is.na(d[[k]]),"NA",sprintf("%.17g",d[[k]]))
    write.table(d,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
}
if(mode %in% c("pasilla","pasilla-matrix","pasilla-legacy")){
    src<-file.path(root,"src/pasilla_1.40.0/pasilla")
    load(file.path(src,"data/pasillaDEXSeqDataSet.RData"))
    ds<-dxd;sm<-as.data.frame(sampleAnnotation(dxd))
    samples<-data.frame(sample_id=as.character(sm$sample),condition=sm$condition,type=sm$type)
    base<-file.path(root,"inputs/pasilla");dir.create(base,recursive=TRUE,showWarnings=FALSE)
    write_tsv(samples,file.path(base,"samples.tsv"))
    write_tsv(data.frame(sample_id=samples$sample_id,path=file.path(src,"inst/extdata",paste0(samples$sample_id,".txt"))),file.path(base,"count-files.tsv"))
    x<-featureCounts(ds);colnames(x)<-samples$sample_id
    write_tsv(data.frame(gene_id=groupIDs(ds),feature_id=featureIDs(ds),x,check.names=FALSE),file.path(base,"counts.tsv"))
    full<-DEXSeqDataSetFromHTSeq(countfiles=file.path(src,"inst/extdata",paste0(samples$sample_id,".txt")),
                                sampleData=data.frame(condition=sm$condition,type=sm$type,row.names=samples$sample_id))
    sub<-match(rownames(ds),rownames(full))
    stopifnot(!anyNA(sub),identical(unname(as.matrix(featureCounts(ds))),unname(as.matrix(featureCounts(full)[sub,,drop=FALSE]))))
    # Extraction of before/after assays from the authentic, archived 46-gene object.
    group<-as.character(groupIDs(ds));feature<-as.character(featureIDs(ds))
    other<-as.matrix(counts(ds))[,as.character(colData(ds)$exon)=="others",drop=FALSE];colnames(other)<-samples$sample_id
    write_tsv(data.frame(gene_id=group,feature_id=feature,other,check.names=FALSE),file.path(base,"other.tsv"))
    if(mode!="pasilla")ds<-DEXSeqDataSet(countData=x,sampleData=data.frame(condition=sm$condition,type=sm$type,row.names=samples$sample_id),featureID=featureIDs(ds),groupID=groupIDs(ds))
    if(mode=="pasilla-legacy")colData(ds)$exon<-factor(as.character(colData(ds)$exon),levels=c("this","others"))
    conditions<-levels(sm$condition);covariate<-"type"
}else if(mode=="airway"){
    base<-file.path(root,"inputs/airway");m<-read.delim(file.path(base,"count-files.tsv"))
    samples<-read.delim(file.path(base,"samples.tsv"));stopifnot(identical(as.character(m$sample_id),as.character(samples$sample_id)))
    conditions<-c("untrt","trt");covariate<-"cell"
    design.data<-data.frame(condition=factor(samples$condition,levels=conditions),cell=factor(samples$cell),row.names=samples$sample_id)
    ds<-DEXSeqDataSetFromHTSeq(countfiles=m$path,sampleData=design.data)
    x<-featureCounts(ds);colnames(x)<-samples$sample_id
    write_tsv(data.frame(gene_id=groupIDs(ds),feature_id=featureIDs(ds),x,check.names=FALSE),file.path(base,"counts.tsv"))
}else if(mode=="transcript"){
    ext<-file.path(root,"src/cummeRbund_2.50.0/cummeRbund/inst/extdata")
    ix<-read.delim(file.path(ext,"isoforms.fpkm_tracking"),check.names=FALSE,stringsAsFactors=FALSE)
    runs<-read.delim(file.path(ext,"read_groups.info"),stringsAsFactors=FALSE)
    runs<-runs[runs$condition %in% c("Fibroblasts","hESC"),]
    x<-read.delim(file.path(ext,"isoforms.read_group_tracking"),stringsAsFactors=FALSE)
    stopifnot(nrow(ix)==1203L,!anyDuplicated(ix$tracking_id),all(x$status=="OK"))
    samples<-data.frame(sample_id=sub("\\.bam$","",runs$file),condition=factor(runs$condition,levels=c("Fibroblasts","hESC")))
    matrix_from<-function(field) {
        z<-vapply(seq_len(nrow(runs)),function(i){
            v<-x[x$condition==runs$condition[i] & x$replicate==runs$replicate_num[i],]
            ind<-match(ix$tracking_id,v$tracking_id);stopifnot(!anyNA(ind),!anyDuplicated(v$tracking_id))
            as.double(v[[field]][ind])},numeric(nrow(ix)))
        colnames(z)<-samples$sample_id;z
    }
    counts.raw<-matrix_from("raw_frags");count<-round(counts.raw);storage.mode(count)<-"integer"
    abund<-matrix_from("FPKM");base<-file.path(root,"inputs/transcript");dir.create(base,recursive=TRUE,showWarnings=FALSE)
    put<-function(x,f)write_tsv(data.frame(gene_id=ix$gene_id,feature_id=ix$tracking_id,x,check.names=FALSE),file.path(base,f))
    put(count,"counts.tsv");put(counts.raw,"estimated-counts.tsv");put(abund,"abundance.tsv");write_tsv(samples,file.path(base,"samples.tsv"))
    ds<-DEXSeqDataSet(countData=count,sampleData=data.frame(condition=samples$condition,row.names=samples$sample_id),featureID=ix$tracking_id,groupID=ix$gene_id)
    conditions<-levels(samples$condition);covariate<-NULL
}else stop("Unknown dataset")
out<-file.path(root,"direct",mode);dir.create(out,recursive=TRUE,showWarnings=FALSE)
writeLines(jsonlite::toJSON(list(samples=nrow(samples),bins=nrow(ds),genes=length(unique(groupIDs(ds))),condition_levels=conditions,
                                 sum_counts=sum(featureCounts(ds)),covariate=covariate),auto_unbox=TRUE,pretty=TRUE),file.path(out,"input.json"))
param<-BiocParallel::SerialParam()
for(key in if(mode=="transcript")c("standard","unfiltered") else c("standard","covariate")) {
    dest<-file.path(out,key);dir.create(dest,showWarnings=FALSE)
    fc<-key!="unfiltered";independent<-key=="standard"
    nuisance<-if(key=="covariate")paste0(" + ",covariate,":exon") else ""
    reduced<-as.formula(paste0("~ sample + exon",nuisance))
    full<-as.formula(paste0("~ sample + exon",nuisance," + condition:exon"))
    dxd<-ds
    warnings<-character()
    result<-withCallingHandlers({
        dxd<-estimateSizeFactors(dxd)
        dxd<-estimateDispersions(dxd,formula=full,BPPARAM=param)
        dxd<-testForDEU(dxd,reducedModel=reduced,fullModel=full,BPPARAM=param)
        if(fc)dxd<-estimateExonFoldChanges(dxd,fitExpToVar="condition",BPPARAM=param)
        DEXSeqResults(dxd,independentFiltering=independent)
    },warning=function(w){warnings<<-c(warnings,conditionMessage(w));invokeRestart("muffleWarning")})
    saveRDS(result,file.path(dest,"results.rds"));saveRDS(dxd,file.path(dest,"fit.rds"))
    frame<-as.data.frame(result)
    keep<-vapply(frame,function(x)is.numeric(x)||is.factor(x)||is.character(x),logical(1L))
    write_tsv(frame[,keep,drop=FALSE],file.path(dest,"results.tsv"))
    q<-perGeneQValue(result);write_tsv(data.frame(groupID=names(q),qvalue=unname(q)),file.path(dest,"gene-qvalues.tsv"))
    write_tsv(data.frame(assay=as.character(colData(dxd)$exon),sample_id=as.character(colData(dxd)$sample),size_factor=sizeFactors(dxd)),file.path(dest,"size-factors.tsv"))
    writeLines(unique(warnings),file.path(dest,"warnings.txt"))
    outj<-list(dataset=mode,model=key,independent_filter=independent,full=deparse(full),reduced=deparse(reduced),
        rows=nrow(frame),columns=names(frame)[keep],finite_p=sum(is.finite(result$pvalue)),finite_padj=sum(is.finite(result$padj)),
        bins_at_fdr_10=sum(result$padj<.1,na.rm=TRUE),genes_at_fdr_10=sum(q<.1,na.rm=TRUE),gene_qvalues=length(q),
        warnings=unique(warnings))
    writeLines(jsonlite::toJSON(outj,auto_unbox=TRUE,pretty=TRUE),file.path(dest,"summary.json"))
}
