# SPDX-License-Identifier: GPL-3.0-or-later
# Reconstruct Script 14 on the public normalized RNA/data matrix with an explicit seed.
args <- commandArgs(TRUE)
if(length(args)!=4)stop("Use prepare_p096_expression.R METADATA.rds RNA_DATA.rds STUDY_PANELS.tsv NEW_DIR")
suppressPackageStartupMessages(library(Matrix))
meta<-readRDS(args[1]);rna<-readRDS(args[2]);panels<-read.delim(args[3],check.names=FALSE)
dest<-args[4]
stopifnot(!file.exists(dest),dir.create(dest),identical(rownames(meta),colnames(rna)))
# Public GSE280569 version 4.0.2 uses renamed fields and the Paediatric age label.
# Use only the complete deposited field set or the complete original Script 14/15 schema.
published<-c("biological_replicate","age_group","high_resolution_MTG_annotation")
required<-c("Biological_replicate","Age_group","MTG_annotation_log_normalised")
if(all(published %in% names(meta))) {
    stopifnot(identical(unique(as.character(meta$brain_region)),"Temporal"))
    meta[required]<-meta[published]
}
source.pediatric<-if("Paediatric" %in% meta$Age_group)"Paediatric" else "Juvenile"
if(!all(required %in% names(meta)))stop(paste("Missing study metadata:",paste(setdiff(required,names(meta)),collapse=", ")))
donors<-meta$Biological_replicate
if(anyNA(donors) || anyNA(meta$Age_group) || anyNA(meta$MTG_annotation_log_normalised))stop("Missing donor, age or subtype")
source.donors<-if(is.factor(donors)) levels(donors) else unique(donors)
source.donors<-intersect(source.donors,unique(as.character(donors)))
minimum<-min(table(as.character(donors)))
# Idents<- preserves factor levels or first appearance. WhichCells then samples each
# identity without replacement in that order and restores the source column order.
set.seed(1)
eligible<-lapply(source.donors,function(d) {
    cells<-rownames(meta)[as.character(donors)==d]
    if(length(cells)>minimum)sample(cells,minimum,replace=FALSE) else cells
})
selected<-which(rownames(meta) %in% unlist(eligible,use.names=FALSE))
stopifnot(length(selected)==minimum*length(source.donors))
roster<-data.frame(cell_id=rownames(meta),donor=as.character(donors),age=as.character(meta$Age_group),
                   subtype=as.character(meta$MTG_annotation_log_normalised),selected=seq_len(nrow(meta)) %in% selected,
                   stringsAsFactors=FALSE)
write.table(roster,file.path(dest,"source-roster.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
wanted<-unique(as.character(panels$gene));genes<-intersect(wanted,rownames(rna))
writeLines(setdiff(wanted,genes),file.path(dest,"missing-published-genes.txt"))
write.table(data.frame(donor=source.donors,source_n=as.integer(table(factor(donors,levels=source.donors))),
                       reconstructed_n=minimum),file.path(dest,"donor-counts.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
for(age in c("pediatric","adult")){
    original<-if(age=="adult")"Adult" else source.pediatric
    idx<-selected[as.character(meta$Age_group[selected])==original]
    if(!length(idx))stop(paste("No source cells for",original))
    root<-file.path(dest,age);dir.create(root)
    annotation<-roster[idx,c("cell_id","subtype","donor","age")]
    write.table(annotation,file.path(root,"labels.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
    data<-as(rna[,idx,drop=FALSE],"dgCMatrix")
    stopifnot(identical(colnames(data),annotation$cell_id),all(is.finite(data@x)))
    writeLines(rownames(data),file.path(root,"genes.txt"))
    writeLines(as.character(dim(data)),file.path(root,"genes-by-cells.dim"))
    writeBin(data@p,file.path(root,"p.i32le"),size=4,endian="little")
    writeBin(data@i,file.path(root,"i.i32le"),size=4,endian="little")
    writeBin(data@x,file.path(root,"x.f64le"),size=8,endian="little")
    # Sparse transcript-by-cell CSC is directly the CSR representation of its transpose.
    out<-gzfile(file.path(root,"published-marker-expression.tsv.gz"),"wt")
    writeLines(paste(c("cell_id",genes),collapse="\t"),out)
    for(first in seq(1L,ncol(data),by=256L)){
        last<-min(ncol(data),first+255L);cols<-first:last
        block<-as.matrix(data[genes,cols,drop=FALSE])
        for(j in seq_along(cols))writeLines(paste(c(colnames(data)[cols[j]],sprintf("%.17g",block[,j])),collapse="\t"),out)
    }
    close(out)
    message(age,": ",nrow(data)," genes, ",ncol(data)," selected nuclei, ",length(genes)," published markers; ",length(data@x)," source nonzeros")
}
