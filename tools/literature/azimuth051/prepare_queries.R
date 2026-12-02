# SPDX-License-Identifier: GPL-3.0-or-later
# Explicit complete software controls, not preparation of any paper's cohort.
a<-commandArgs(TRUE);stopifnot(length(a)==3L,a[[3]]=="ALLOW_COMPLETE_INPUT_PREPARATION")
root<-normalizePath(a[[1]],mustWork=TRUE);out<-a[[2]]
stopifnot(!dir.exists(out));dir.create(out,mode="0700")
.libPaths(c(file.path(root,"library"),.libPaths()))
suppressPackageStartupMessages(library(Seurat))
options(warn=1,Seurat.nthreads=1L)
source<-file.path(root,"references/prepared-v1/query")
stopifnot(as.character(packageVersion("Seurat"))=="6.0.1")
archive<-file.path(source,"pbmcsca.SeuratData_3.0.0.tar.gz")
stopifnot(tools::md5sum(archive)=="6eb6dad07367ea8861027200196b096c")
unpack<-file.path(out,"pbmc-source");dir.create(unpack)
untar(archive,files="pbmcsca.SeuratData/data/pbmcsca.rda",exdir=unpack)
e<-new.env(parent=emptyenv());load(file.path(unpack,"pbmcsca.SeuratData/data/pbmcsca.rda"),envir=e)
stopifnot(identical(ls(e),"pbmcsca"))
# Read the published raw RNA count slot, without normalization or object updates.
counts<-slot(slot(e$pbmcsca,"assays")[["RNA"]],"counts")
stopifnot(is(counts,"dgCMatrix"),ncol(counts)==31021L)
saveRDS(counts,file.path(out,"pbmc-counts.rds"),compress=FALSE,version=3)
summary<-list(pbmc=list(genes=nrow(counts),cells=ncol(counts),stored_entries=length(counts@x),source_package="pbmcsca.SeuratData3.0.0",
    full_source_RNA_counts=TRUE,no_cell_or_gene_selection=TRUE,source_object_updated=FALSE))
rm(e,counts);gc()
unpack<-file.path(out,"liver-source");dir.create(unpack)
members<-paste0("rawData_human/countTable_human/",c("barcodes.tsv.gz","features.tsv.gz","matrix.mtx.gz"))
unzip(file.path(source,"rawData_human.zip"),files=members,exdir=unpack)
data<-file.path(unpack,"rawData_human/countTable_human")
genes<-readLines(gzfile(file.path(data,"features.tsv.gz")));cells<-readLines(gzfile(file.path(data,"barcodes.tsv.gz")))
stopifnot(length(genes)==32738L,length(cells)==272867L,!anyNA(genes),!anyNA(cells),
    !anyDuplicated(genes),!anyDuplicated(cells),all(nzchar(genes)),all(nzchar(cells)))
# In this original Seurat edition unique.features=FALSE leaves rownames unset.
# The complete raw names were proved unique above, so the unchanged default
# make.unique branch is an identity, checked against every raw name below.
counts<-Seurat::Read10X(data.dir=data,gene.column=1,unique.features=TRUE)
stopifnot(is(counts,"dgCMatrix"),identical(rownames(counts),genes),identical(colnames(counts),cells),length(counts@x)==351710660L)
saveRDS(counts,file.path(out,"liver-counts.rds"),compress=FALSE,version=3)
summary$liver<-list(genes=nrow(counts),cells=ncol(counts),stored_entries=length(counts@x),
    full_source_RNA_counts=TRUE,no_cell_or_gene_selection=TRUE,before_QC=TRUE,ADT_assays_selected=FALSE,
    original_demo_QC_or_50000_cell_downsampling_applied=FALSE)
summary$status<-"COMPLETE_FULL_PUBLISHED_RNA_CONTROL_INPUTS_ONLY"
summary$biological_study_validation<-FALSE;summary$whole_goal_complete<-FALSE
jsonlite::write_json(summary,file.path(out,"PREPARED-INPUTS.json"),auto_unbox=TRUE,pretty=TRUE,digits=NA)
cat("COMPLETE_FULL_PUBLISHED_RNA_CONTROL_INPUTS_ONLY\n")
