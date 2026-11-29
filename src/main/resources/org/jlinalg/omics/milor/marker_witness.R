# Independent source-prefix witness; GPL3 Milo semantics, unchanged original fits.
marker_leaf_witness<-function(x,da,column,sample.column,whole.result,out){
    groups<-da[[column]];names(groups)<-da$Nhood;order.groups<-unique(groups);nhs<-nhoods(x)
    fake<-data.frame(CellID=colnames(x)[Matrix::rowSums(nhs)>0],Nhood.Group=rep(NA,sum(Matrix::rowSums(nhs)>0)));rownames(fake)<-fake$CellID
    for(i in seq_along(order.groups)){
        selected<-which(groups==order.groups[i]);nhs<-nhs[Matrix::rowSums(nhs)>0,];covered<-Matrix::rowSums(nhs[,selected,drop=FALSE])>0
        fake[covered,"Nhood.Group"]<-ifelse(is.na(fake[covered,"Nhood.Group"]),order.groups[i],NA)
    }
    fake<-fake[!is.na(fake$Nhood.Group),];expr<-logcounts(x)[,fake$CellID]
    fake$sample_id<-colData(x)[fake$CellID,sample.column];fake$sample_group<-paste(fake$sample_id,fake$Nhood.Group,sep="_")
    sample.groups<-unique(fake$sample_group);a<-matrix(0,nrow=nrow(expr),ncol=length(sample.groups),dimnames=list(rownames(expr),sample.groups))
    for(i in seq_along(sample.groups)){
        ix<-which(fake$sample_group==sample.groups[i]);a[,i]<-if(length(ix)>1L)Matrix::rowMeans(expr[,ix])else expr[,ix]
    }
    meta<-unique(fake[,c("sample_group","Nhood.Group")]);rownames(meta)<-meta$sample_group
    saveRDS(list(assigned_cells=fake,aggregated_logcounts=a,metadata=meta),file.path(out,"complete-marker-prefit-witness.rds"))
    raw.results<-list();outputs<-list();diagnostics<-list();detected<-apply(a,2L,function(z)sum(z>0))
    for(i in seq_along(order.groups)){
        m<-meta;m$Test<-"Ref";m$Test[meta$Nhood.Group==order.groups[i]]<-"Test";model<-model.matrix(~0+Test,data=m);rownames(model)<-rownames(m)
        with.offset<-cbind(detected,model)
        raw<-source_capture(paste0("marker-leaf-",i),miloR:::.perform_lognormal_dge(a,model,model.contrasts="TestTest - TestRef",gene.offset=TRUE),out)
        raw.results[[as.character(order.groups[i])]]<-raw
        diagnostics[[i]]<-list(group=order.groups[i],all_genes=nrow(a),aggregated_sample_groups=ncol(a),detected_gene_range=range(detected),design_columns=ncol(with.offset),design_rank=qr(with.offset)$rank,
            NA_adjusted_p_assignments=sum(is.na(raw$adj.P.Val)),infinite_logFC_assignments=sum(is.infinite(raw$logFC)))
        # Explicit original whole-function assignments, for comparison only.
        raw$adj.P.Val[is.na(raw$adj.P.Val)]<-1;raw$logFC[is.infinite(raw$logFC)]<-0
        raw<-raw[,c("logFC","adj.P.Val")];colnames(raw)<-paste(colnames(raw),order.groups[i],sep="_");raw$GeneID<-rownames(raw);outputs[[i]]<-raw
    }
    saveRDS(raw.results,file.path(out,"complete-original-raw-marker-leaves.rds"))
    merged<-Reduce(function(X,Y)merge(X,Y,by="GeneID",all=TRUE),outputs);colnames(merged)<-gsub(colnames(merged),pattern="^[0-9]+\\.",replacement="")
    same<-identical(merged,whole.result)
    put_json(list(status="RECORDED_COMPLETE_MARKER_RAW_LEAF_WITNESS",actual_group_count=length(order.groups),diagnostics=diagnostics,
        complete_merged_output_identical_to_original_whole_function=same,upstream_original_assignments=c("NA adjusted p-values become1","Infinite logFC becomes0"),
        native_marker_refit=FALSE),file.path(out,"marker-leaf-witness.json"))
    stopifnot(same,all(vapply(diagnostics,function(r)r$NA_adjusted_p_assignments==0L&&r$infinite_logFC_assignments==0L&&r$design_rank==r$design_columns,logical(1))))
    invisible(length(order.groups))
}
