# Compare complete original statistical assays, printed outputs and P201 study postprocessing.
suppressPackageStartupMessages(library(DEXSeq))
args <- commandArgs(trailingOnly=TRUE)
work <- normalizePath(args[[1]])
jar <- args[[2]]
dest <- args[[3]]
profiles <- list()
equal_assays <- function(a,b) {
    expected <- names(SummarizedExperiment::assays(a))
    stopifnot(identical(expected,names(SummarizedExperiment::assays(b))))
    for (k in expected) stopifnot(identical(SummarizedExperiment::assay(a,k),SummarizedExperiment::assay(b,k)))
    expected
}
for (profile in c("standard","p201")) {
    original <- file.path(work,paste0("direct-",profile))
    package <- file.path(work,paste0("package-",profile))
    raw <- readRDS(file.path(original,"results.rds"))
    candidate <- readRDS(file.path(package,"original/results.rds"))
    fit <- readRDS(file.path(original,"fit.rds"))
    packaged_fit <- readRDS(file.path(package,"original/fit.rds"))
    assays <- equal_assays(fit,packaged_fit)
    cols <- setdiff(names(raw),c("genomicData","countData","transcripts"))
    n_values <- max_error <- 0
    check <- function(x,y) {
        a <- as.numeric(x);b <- as.numeric(y)
        stopifnot(length(a)==length(b),identical(is.na(a),is.na(b)),identical(is.finite(a),is.finite(b)))
        ok <- is.finite(a)
        d <- abs(a[ok]-b[ok])
        n_values <<- n_values+length(a)
        if (length(d)) max_error <<- max(max_error,max(d))
        stopifnot(all(d<=2e-13*pmax(1,abs(a[ok]))))
    }
    result <- read.delim(file.path(package,"results.tsv"),check.names=FALSE)
    for (k in cols) {
        stopifnot(identical(raw[[k]],candidate[[k]]))
        if (k %in% c("groupID","featureID")) stopifnot(identical(as.character(raw[[k]]),as.character(result[[k]])))
        else check(raw[[k]],result[[k]])
    }
    stopifnot(identical(raw$countData,candidate$countData),identical(raw$genomicData,candidate$genomicData),identical(raw$transcripts,candidate$transcripts))
    q <- readRDS(file.path(original,"geneq.rds"))
    supplied <- read.delim(file.path(package,"per-gene.tsv"))
    stopifnot(identical(names(q),as.character(supplied$groupID)))
    check(q,supplied$qvalue)
    f <- read.delim(file.path(package,"size-factors.tsv"))
    check(sizeFactors(fit)[seq_len(nrow(f))],f$size_factor)
    rec <- list(transcripts=nrow(raw),genes=length(unique(raw$groupID)),original_object_columns=length(names(raw)),
                identical_original_result_columns=as.list(names(raw)),identical_fit_assays=as.list(assays),scalar_tsv_columns=as.list(cols),
                original_finite_p=sum(is.finite(raw$pvalue)),original_finite_padj=sum(is.finite(raw$padj)),gene_qvalues=length(q))
    if (profile=="p201") {
        expected <- readRDS(file.path(original,"usage.rds"))
        frac <- read.delim(file.path(package,"fractions.tsv"),check.names=FALSE)
        check(expected$fractions,as.matrix(frac[,-(1:2)]))
        usage <- read.delim(file.path(package,"usage.tsv"),check.names=FALSE)
        for (k in setdiff(names(expected),c("fractions","significant_switch"))) check(expected[[k]],usage[[k]])
        stopifnot(identical(unname(as.logical(expected$significant_switch)),usage$significant_switch))
        i <- usage$gene_id=="ERAP2"
        rec$fraction_values <- length(expected$fractions)
        rec$significant_switches <- sum(usage$significant_switch,na.rm=TRUE)
        rec$public_anchor <- usage[i,c("gene_id","feature_id","IF1","IF2","dIF","isoform_switch_q_value","significant_switch")]
        w <- readLines(file.path(package,"upstream-warnings.txt"))
        rec$robust_nonconvergence_warnings <- sum(grepl("failed to converge",w,fixed=TRUE))
    }
    rec$checked_tsv_numeric_cells <- n_values
    rec$max_absolute_tsv_serialization_difference <- max_error
    profiles[[profile]] <- rec
}
jsonlite::write_json(list(status="PASS",jar_sha256=jar,release=as.character(packageVersion("DEXSeq")),
    study="E-GEUV-1",sample_count=6,conditions=list(AA=2,G_carrier=4),profiles=profiles,
    limitation="Six public TSI lymphoblastoid samples, illustrative rs2248374 contrast with a predeclared gene-symbol panel and measured depth covariate; not the P201 population analysis."),
    dest,pretty=TRUE,auto_unbox=TRUE,digits=NA,na="null")
