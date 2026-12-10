# SPDX-License-Identifier: GPL-3.0-or-later
# Decode each study separately, preserving its original variant universe and stored units.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
read_input <- function(p) read.delim(p,check.names=FALSE,colClasses="character",quote="",comment.char="",na.strings=character())
studies <- read_input(args[1]); genes <- read_input(args[2]); out <- args[3]; build <- args[4]
stopifnot(identical(names(studies),c("study","prefix")),identical(names(genes),"gene"),nrow(genes)>0,
          !anyDuplicated(studies$study),!anyDuplicated(studies$prefix),!anyDuplicated(genes$gene))
source("Apex2R.r")
options(assumeMissingCovZero=FALSE,digits=17)
cohorts <- lapply(studies$prefix,function(p) sumStats$new(p))
score_file <- file.path(out,"scores.tsv")
cov_file <- file.path(out,"covariance.tsv")
summary_file <- file.path(out,"import-summary.tsv")
writeLines("gene\tstudy\tbuild\tvariant\tn\tnull_df\tnull_rss\tscore\tvariance",score_file)
writeLines("gene\tstudy\tvariant1\tvariant2\tcovariance",cov_file)
writeLines("gene\tstudy\tvariants\tcovariances",summary_file)
append_rows <- function(x,p) write.table(x,p,sep="\t",quote=FALSE,row.names=FALSE,col.names=FALSE,append=TRUE,na="NA")
for(gene in sort(genes$gene,method="radix")){
    present <- vapply(cohorts,function(co) gene %in% co$genes,logical(1))
    if(!any(present)) stop(paste("Gene absent from every cohort:",gene))
    for(i in which(present)){
        co <- cohorts[[i]]; id <- studies$study[i]
        if(sum(co$genes==gene)!=1L)stop(paste("Ambiguous unversioned gene:",gene,id))
        x <- co$getSuffStats(gene); markers <- co$getSNPs(gene)
        original <- with(markers,paste(chr,pos,ref,alt,sep="_"))
        if(!identical(original,rownames(x$XtX)) || !identical(original,colnames(x$XtX)) || length(original)!=length(x$Xty))
            stop(paste("Variant label or order disagreement:",gene,id))
        variant <- with(markers,paste(chr,pos,toupper(ref),toupper(alt),sep=":"))
        if(!length(variant)||anyDuplicated(variant)) stop(paste("Empty or duplicate variant identifiers:",gene,id))
        if(any(!is.finite(x$XtX)))stop(paste("Missing/nonfinite genotype covariance:",gene,id,". Recreate the APEX store with a wider window."))
        if(!isTRUE(all.equal(x$XtX,t(x$XtX),tolerance=0)) || any(!is.finite(x$Xty)) || any(diag(x$XtX)<0) ||
           !is.finite(x$yty) || x$yty<=0 || x$n_samples<=x$n_covariates || any(diag(x$XtX)==0 & x$Xty!=0))
            stop(paste("Invalid or inconsistent stored moments:",gene,id))
        sc <- data.frame(gene=gene,study=id,build=build,variant=variant,n=x$n_samples,null_df=x$n_samples-x$n_covariates,
                         null_rss=x$yty,score=x$Xty,variance=diag(x$XtX))
        append_rows(sc,score_file)
        k <- length(variant)
        if(k>1L) for(j in seq_len(k-1L)){
            cols <- seq.int(j+1L,k)
            append_rows(data.frame(gene=gene,study=id,variant1=variant[j],variant2=variant[cols],
                                   covariance=x$XtX[j,cols]),cov_file)
        }
        append_rows(data.frame(gene=gene,study=id,variants=k,covariances=k*(k-1)/2),summary_file)
    }
}
