# GPL-3.0-or-later. Drive the unmodified MIT-licensed Apex2R source.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==5L)
studies_file <- args[1]
signals_file <- args[2]
model <- args[3]
destination <- args[4]
covariance <- args[5]
if (!model %in% c("homogeneous","heterogeneous") || !covariance %in% c("preserve","zero")) stop("Invalid mode")
read_input <- function(path) read.delim(path, check.names=FALSE, colClasses="character", na.strings=character(),
                                        quote="", comment.char="", stringsAsFactors=FALSE)
studies <- read_input(studies_file)
signals <- read_input(signals_file)
if (!identical(names(studies),c("study","prefix")) || !nrow(studies) || anyDuplicated(studies$study) || any(!nzchar(studies$study)) || any(!nzchar(studies$prefix))) stop("Expected a nonempty study/prefix TSV")
if (!identical(names(signals),c("gene","variant")) || !nrow(signals) || anyDuplicated(signals) || any(!nzchar(signals$gene)) || any(!nzchar(signals$variant))) stop("Expected a nonempty distinct gene/variant TSV")
for (pkg in c("data.table","Matrix","Rcpp")) if (!requireNamespace(pkg,quietly=TRUE)) stop(paste("Missing R package",pkg))
source("Apex2R.r")
source("cond_p.R")
options(assumeMissingCovZero=(covariance=="zero"), digits=17)
meta <- do.call(metaSumStats$new, as.list(setNames(studies$prefix,studies$study)))
warnings_seen <- character()
emit <- function() {
    output_path <- file.path(destination,"isolated.tsv")
    wrote <- FALSE
    for (gene in unique(signals$gene)) {
        leads <- signals$variant[signals$gene==gene]
        if (length(leads)<2L) stop(paste("At least two distinct selected variants required for",gene))
        obj <- meta$getSuffStats(gene,include_single_studies=TRUE)
        variants <- rownames(obj$XtX)
        if (!length(variants) || anyDuplicated(variants) || !all(leads %in% variants)) stop(paste("Unrecognized gene or selected variant:",gene))
        if (any(!vapply(obj$studies,function(x) identical(rownames(x$XtX),variants),logical(1)))) stop(paste("Inconsistent study variant indexing:",gene))
        if (covariance=="preserve" && anyNA(obj$XtX)) stop(paste("Missing covariance for",gene,"- rebuild upstream store with a wider window or select --missing-covariance zero"))
        result <- loop_gene(gene=gene,c_list=leads,heter=(model=="heterogeneous"),meta=meta)
        expected <- lapply(leads,function(v) variants[!variants %in% setdiff(leads,v)])
        if (!identical(as.character(result$not_c),rep(leads,lengths(expected)))) stop("Unexpected Apex2R output order")
        # Upstream rbind creates synthetic row names for repeated variant labels in different conditioning sets.
        table <- data.frame(gene=gene,held_out=result$not_c,variant=unlist(expected,use.names=FALSE),
             U=result$U_star,V=result$V_star,S=result$S_star,beta=result$beta_star,se=result$se_star,
             df=result$df_star,pvalue=result$pval,check.names=FALSE)
        finite <- is.finite(table$df) & is.finite(table$beta) & is.finite(table$se) & is.finite(table$pvalue)
        sentinel <- finite & table$df==0 & table$pvalue==1 & table$beta==0 & table$se==0
        table$status <- ifelse(sentinel,"UPSTREAM_RSQ_OR_MISSING_SENTINEL",ifelse(finite,"OK","UPSTREAM_NONFINITE"))
        if (any(sentinel)) warning(sprintf("%s has %d original zero-beta/zero-SE sentinel row(s). Inspect the status column before interpreting these associations.",gene,sum(sentinel)))
        if (any(!finite)) warning(sprintf("%s has %d nonfinite original association row(s). Inspect the input moments and status column.",gene,sum(!finite)))
        write.table(table,output_path,sep="\t",row.names=FALSE,col.names=!wrote,append=wrote,quote=FALSE,na="NA")
        wrote <- TRUE
    }
}
withCallingHandlers(emit(),warning=function(w) {
    warnings_seen <<- unique(c(warnings_seen,conditionMessage(w)))
    invokeRestart("muffleWarning")
})
writeLines(warnings_seen,file.path(destination,"warnings.txt"))
