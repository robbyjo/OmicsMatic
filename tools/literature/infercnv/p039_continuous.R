# Summarize the continuous, reference-adjusted stage of each genuine P039 assay before HMM or denoising.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, !file.exists(args[[2]]))
suppressPackageStartupMessages(library(infercnv))
stopifnot(as.character(packageVersion("infercnv"))=="1.3.3")
work <- normalizePath(args[[1]])
ids <- c("SCP2171","SCP2176")
sha <- function(path) strsplit(system2("sha256sum",shQuote(path),stdout=TRUE)," ",fixed=TRUE)[[1]][1]
measure <- function(path) {
    fit <- readRDS(path)
    x <- fit@expr.data
    ix <- which(as.character(fit@gene_order$chr)=="chr6")
    stopifnot(identical(rownames(fit@gene_order),rownames(x)),length(ix)>0L)
    group <- fit@observation_grouped_cell_indices
    stopifnot(all(c("tumour-1","tumour-2") %in% names(group)))
    m <- vapply(group[c("tumour-1","tumour-2")],function(k) mean(x[ix,k,drop=FALSE]),0)
    list(stage_object_sha256=sha(path),genes=nrow(x),cells=ncol(x),chr6_genes=length(ix),
         tumour_cells=as.list(lengths(group[c("tumour-1","tumour-2")])), mean=as.list(m),
         tumour1_minus_tumour2=unname(m[1]-m[2]))
}
name <- "14_invert_log_transformHMMi6.infercnv_obj"
analyses <- lapply(setNames(ids,ids),function(id) measure(file.path(work,paste0(id,"-direct"),name)))
receipt <- list(package=as.character(packageVersion("infercnv")),R=R.version.string,source="P039-INPUTS.json",
                checkpoint=name,scope="Original, unmodified inferCNV after reference adjustment, chromosome smoothing and inverse log transformation. These values precede HMM decoding, Bayesian filtering and final denoising.",
                metric="Mean across retained chromosome 6 genes and all fitted cells in each annotated tumour cluster.",
                reported_comparison="Figure 4d and Extended Data Figure 8f show lower relative expression in tumour-1. P039-FIGURES.json records the displayed direction from the original paper.",
                analyses=analyses)
jsonlite::write_json(receipt,args[[2]],auto_unbox=TRUE,digits=16,pretty=TRUE)
