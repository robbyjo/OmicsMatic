# SPDX-License-Identifier: GPL-3.0-or-later
# Extract the deposited S4 slots without changing feature names, cells or normalized values.
args<-commandArgs(TRUE)
if(length(args)!=2L)stop("Use unpack_p096_seurat.R GSE280569_Steyn_etal_seurat_object.rds.gz NEW_DIR")
suppressPackageStartupMessages(library(Matrix))
if(file.exists(args[2]) || !dir.create(args[2]))stop("Choose a new writable output directory")
# GEO wraps an already compressed RDS in a second gzip stream.
obj<-readRDS(gzcon(gzfile(args[1],"rb")))
meta<-attr(obj,"meta.data")
rna<-attr(attr(obj,"assays")[["RNA"]],"data")
stopifnot(inherits(rna,"sparseMatrix"),is.data.frame(meta),identical(colnames(rna),rownames(meta)))
required<-c("biological_replicate","age_group","brain_region","high_resolution_MTG_annotation")
stopifnot(all(required %in% colnames(meta)),identical(unique(as.character(meta$brain_region)),"Temporal"))
saveRDS(meta,file.path(args[2],"source-metadata.rds"),compress=FALSE)
saveRDS(rna,file.path(args[2],"source-rna-data.rds"),compress=FALSE)
writeLines(c(paste("Seurat version",as.character(attr(obj,"version"))),paste("RNA/data",class(rna)),
             paste("genes",nrow(rna)),paste("nuclei",ncol(rna))),file.path(args[2],"source-format.txt"))
