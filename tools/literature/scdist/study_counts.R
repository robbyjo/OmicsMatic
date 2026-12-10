# Cross-check a public Matrix Market assay against the study's own per-cell QC.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=1L) stop("Supply the directory populated by study_inputs.py")
setwd(normalizePath(args[1],mustWork=TRUE))
suppressPackageStartupMessages(library(Matrix))
meta <- read.delim("metadata-private.tsv",check.names=FALSE,stringsAsFactors=FALSE)
barcodes <- readLines("LHX2/barcodes.tsv")
genes <- read.delim("LHX2/features.tsv",header=FALSE,stringsAsFactors=FALSE)
stopifnot(identical(barcodes,meta$Barcode),length(barcodes)==29379,nrow(genes)==36602)
M <- as(readMM("LHX2/matrix.mtx"),"CsparseMatrix")
stopifnot(identical(dim(M),c(nrow(genes),length(barcodes))),length(M@x)==159158885)
rownames(M) <- make.unique(genes[[2]])
colnames(M) <- barcodes
counts <- colSums(M)
features <- diff(M@p)
mito <- grepl("^MT-",rownames(M))
mt.pct <- 100*colSums(M[mito,,drop=FALSE])/counts
qc <- list(status="MEASURED",barcodes=length(barcodes),features=nrow(M),nonzero=length(M@x),
    original_nonunique_feature_names=sum(duplicated(genes[[2]])),
    total_count_exact=sum(counts==meta$nCount_RNA),detected_feature_exact=sum(features==meta$nFeature_RNA),
    reported_mt_percent_agrees_at_1e_6=sum(abs(mt.pct-meta$percent.mt)<1e-6),
    mitochondrial_gene_rows=sum(mito),reconstruction="Read the published Matrix Market integer entries with unique feature symbols.")
jsonlite::write_json(qc,"STUDY-MATRIX-CHECK.json",auto_unbox=TRUE,pretty=TRUE,digits=15)
saveRDS(M,"study-counts.rds",compress=FALSE)
