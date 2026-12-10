# Reconstruct one RNA counts layer from the public MEX, then use the authors' normalization.
args <- commandArgs(trailingOnly=TRUE)
if(length(args)!=2 || !args[2] %in% c("sh4","sh7")) stop("Supply PRIVATE_STAGE sh4|sh7")
setwd(normalizePath(args[1],mustWork=TRUE))
# Print each source warning while its call is still available. Capture stderr in the private normalization log.
options(warn=1)
suppressPackageStartupMessages(library(Seurat))
suppressPackageStartupMessages(library(sctransform))
stopifnot(as.character(packageVersion("sctransform"))=="0.4.3")
options(future.globals.maxSize=32*1024^3)
M <- readRDS("study-counts.rds")
meta <- read.delim("metadata-private.tsv",stringsAsFactors=FALSE,check.names=FALSE)
rownames(meta) <- meta$Barcode
stopifnot(identical(rownames(meta),colnames(M)))
keep <- meta$Condition %in% c("Ctrl",args[2])
meta <- meta[keep,,drop=FALSE]
meta$orig.ident <- meta$Replicate
meta$Batch <- substring(meta$orig.ident,nchar(meta$orig.ident))
if(args[2]=="sh7") for(nm in c("Condition","Batch","class","orig.ident")) meta[[nm]] <- factor(meta[[nm]])
object <- CreateSeuratObject(counts=M[,keep,drop=FALSE],meta.data=meta)
rm(M);invisible(gc())
object <- SCTransform(object,vars.to.regress="percent.mt",verbose=TRUE)
norm <- GetAssayData(object,assay="SCT",layer="data")
stopifnot(identical(colnames(norm),rownames(meta)),nrow(norm)>0,all(is.finite(norm@x)))
saveRDS(norm,file=paste0(args[2],"-sct.rds"),compress=FALSE)
write.table(data.frame(cell=rownames(meta),Condition=meta$Condition,Batch=meta$Batch,class=meta$class,orig.ident=meta$orig.ident),
    file=paste0(args[2],"-meta.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
jsonlite::write_json(list(contrast=args[2],retained_features=nrow(norm),cells=ncol(norm),nonzero_values=length(norm@x),
    Seurat=as.character(packageVersion("Seurat")),SeuratObject=as.character(packageVersion("SeuratObject")),
    sctransform=as.character(packageVersion("sctransform")),glmGamPoi_available=requireNamespace("glmGamPoi",quietly=TRUE),
    R=as.character(getRversion()),construction="One RNA layer from the exported Matrix Market assay. The original object layers and Seurat wrapper version are unreported.",
    normalization="SCTransform vars.to.regress='percent.mt', then SCT assay data layer."),
    path=paste0(args[2],"-normalization.json"),auto_unbox=TRUE,pretty=TRUE)
