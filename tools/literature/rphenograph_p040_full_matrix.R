# Write a round-trippable all-cell numeric TSV from one verified P040 reduction.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=4L) stop("Usage: Rscript rphenograph_p040_full_matrix.R PREPARED REDUCTION OUTPUT_TSV RECEIPT_JSON")
key <- match.arg(args[2L],c("fastMNN_patient_ki67","fastMNN"))
root <- args[1L]; dest <- args[3L]; receipt <- args[4L]
if (file.exists(dest) || file.exists(receipt)) stop("Use a fresh full-matrix output and receipt")
suppressPackageStartupMessages(library(data.table))
ids <- fread(file.path(root,"all-labels.tsv"),select="cell",colClasses=c(cell="character"))$cell
x <- readRDS(file.path(root,paste0(key,".rds")))
stopifnot(identical(dim(x),c(870277L,30L)),identical(ids,as.character(seq_len(nrow(x)))))
features <- colnames(x)
if(is.null(features)) features <- paste0("component_",seq_len(ncol(x)))
stopifnot(!anyDuplicated(features),all(is.finite(x)))
for(i in seq.int(1L,nrow(x),by=8192L)) {
    keep <- i:min(i+8191L,nrow(x))
    formatted <- lapply(seq_len(ncol(x)),function(j) {
        original <- x[keep,j]
        text <- sprintf("%.17g",original)
        stopifnot(identical(unname(as.numeric(text)),unname(as.numeric(original))))
        text
    })
    tab <- as.data.table(setNames(formatted,features))
    tab[,cell:=ids[keep]]
    setcolorder(tab,c("cell",features))
    fwrite(tab,dest,sep="\t",col.names=i==1L,append=i!=1L,quote=FALSE)
}
setDTthreads(2L)
unique_rows <- uniqueN(as.data.table(x))
gaps <- vapply(seq_len(ncol(x)), function(j) {
    delta <- diff(sort(unique(x[,j]), method="radix"))
    if (any(delta > 0)) min(delta[delta > 0]) else Inf
}, numeric(1))
jsonlite::write_json(list(unique_feature_rows=unique_rows,minimum_positive_axis_gap=min(gaps),reduction=key,cells=nrow(x),features=ncol(x),
                          output_bytes=unname(file.info(dest)$size),verified_numeric_roundtrips=length(x),
                          seed=1L,k=40L),receipt,auto_unbox=TRUE,pretty=TRUE,digits=NA)
