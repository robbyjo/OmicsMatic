# Verify public study matrices against the archived author notebook and final study input.
# Input directory holds the safely extracted public RDS files and notebook-derived panel TSV.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==1L)
setwd(args[1])
suppressPackageStartupMessages(library(jsonlite))
author <- read.delim("notebook-aggregates.tsv",check.names=FALSE,na.strings="NA")
files <- list.files("released",pattern="[.]rds$",recursive=TRUE,full.names=TRUE)
panels <- list()
axis <- list()
for (f in files) {
    panel <- sub("[.]rds$","",basename(f))
    center <- basename(dirname(f))
    pair <- readRDS(f)
    stopifnot(setequal(names(pair),c("missense","truncating")))
    m <- pair$missense
    z <- pair$truncating
    stopifnot(identical(dimnames(m),dimnames(z)),all(m %in% c(0,1)),all(z %in% c(0,1)))
    expected <- author[author$panel==panel,,drop=FALSE]
    stopifnot(nrow(expected)==1L,sum(m)==expected$missense,sum(z)==expected$truncating)
    if (is.null(dim(m))) {
        stopifnot(is.na(expected$samples),length(m)>1,identical(names(m),names(z)),!anyDuplicated(names(m)),
                  !any(startsWith(names(m),"GENIE-")))
        n <- 1; p <- length(m)
    } else {
        n <- nrow(m);p <- ncol(m)
        stopifnot(n==expected$samples,p==expected$genes,!anyDuplicated(rownames(m)),!anyDuplicated(colnames(m)))
        axis[[panel]] <- rownames(m)
    }
    panels[[panel]] <- data.frame(center=center,panel=panel,samples=n,genes=p,missense=sum(m),
        truncating=sum(z),cells_per_class=n*p,notebook_shape_available=!is.null(dim(m)))
}
panels <- do.call(rbind,panels)
stopifnot(nrow(panels)==113L,!anyDuplicated(unlist(axis)),sum(panels$samples)==171195)
write.table(panels,"published-panel-aggregates.tsv",sep="\t",row.names=FALSE,quote=FALSE)
files2 <- list.files("final-inputs",pattern="^pan_can",full.names=TRUE)
final <- lapply(files2,function(f) {
    x <- readRDS(f)$M$M
    stopifnot(identical(dimnames(x$missense),dimnames(x$truncating)))
    data.frame(cohort=basename(f),genes=nrow(x$missense),samples=ncol(x$missense))
})
final <- do.call(rbind,final)
stopifnot(nrow(final)==5,sum(final$samples)==74136)
base <- readRDS("released/MSK/MSK-IMPACT468.rds")
shared <- list()
for (f in list.files("final-inputs",pattern="^msk_panel_p_468_",full.names=TRUE)) {
    target <- readRDS(f)$M$M
    for (kind in c("missense","truncating")) {
        x <- target[[kind]];y <- base[[kind]]
        genes <- rownames(x);samples <- colnames(x)
        stopifnot(all(genes %in% colnames(y)),all(samples %in% rownames(y)))
        observed <- t(y[samples,genes,drop=FALSE])
        stopifnot(all(x==observed))
        shared[[paste(f,kind)]] <- data.frame(cohort=basename(f),type=kind,samples=length(samples),genes=length(genes),
            entries=length(x),positives=sum(x),mismatches=sum(x!=observed))
    }
}
shared <- do.call(rbind,shared)
result <- list(notebook_source_sha256="ed7ad8e4420f6c60a1002379b95f2b3abb5cc8a3c3b7fb10e9d1e6e673071e7b",
              metadata_samples=198041,MAF_rows_after_metadata=1840311,MAF_samples=171195,considered_gene_MAF_rows=1294806,
              metadata_samples_without_a_MAF_row=198041-171195,panel_count=nrow(panels),centers=length(unique(panels$center)),
              ordinary_matrix_pairs=sum(panels$notebook_shape_available),one_sample_vectors=sum(!panels$notebook_shape_available),
              zero_sample_panels=sum(panels$samples==0),all_published_panel_positive_sums_matched=TRUE,
              identified_unique_samples=length(unique(unlist(axis))),unidentified_one_sample_rows=sum(!panels$notebook_shape_available),
              total_cells_both_classes=2*sum(panels$cells_per_class),hotspot_positives=sum(panels$missense),truncating_positives=sum(panels$truncating),
              final_cohorts=final,final_cohort_samples=sum(final$samples),MSK468_subcohort_checks=shared,
              MSK468_cross_release_entries=sum(shared$entries),MSK468_cross_release_mismatches=sum(shared$mismatches))
write_json(result,"published-comparison.json",pretty=TRUE,auto_unbox=TRUE,digits=16)
