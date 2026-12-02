# Repackage the same public DH1a patch in the upstream classic Visium layout.
suppressPackageStartupMessages(library(SingleCellExperiment))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2,dir.create(args[2]))
sce <- readRDS(args[1])
mex <- file.path(args[2],"filtered_feature_bc_matrix")
spatial <- file.path(args[2],"spatial")
stopifnot(dir.create(mex),dir.create(spatial))
tsv <- function(x,name) {
    con <- gzfile(file.path(mex,name),"wt")
    on.exit(close(con))
    write.table(x,con,col.names=FALSE,row.names=FALSE,sep="\t",quote=FALSE)
}
tsv(data.frame(id=paste0("feature",seq_len(nrow(sce))),symbol=rownames(sce),type="Gene Expression"),"features.tsv.gz")
tsv(colnames(sce),"barcodes.tsv.gz")
m <- file.path(mex,"matrix.mtx")
Matrix::writeMM(counts(sce),m)
stopifnot(system2("gzip",m)==0)
write.table(data.frame(colnames(sce),1,sce$row,sce$col,sce$imagerow,sce$imagecol),
    file.path(spatial,"tissue_positions_list.csv"),sep=",",row.names=FALSE,col.names=FALSE,quote=FALSE)
