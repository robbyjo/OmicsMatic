# Independent downstream calculation using R's unmodified stats::p.adjust.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L || dir.exists(args[2L])) stop("Usage: study_bh.R AUTHOR_GENE.txt.gz NEW_DIR")
dir.create(args[2L], recursive=TRUE)
a <- read.table(gzfile(args[1L]), colClasses="character", header=FALSE, comment.char="", quote="")
stopifnot(ncol(a)==24L)
slopes <- c(0,.25,.5,.75,1,1.5,2,2.5,3,3.5,4,4.5,5,7.5,10)
labels <- c("unweighted", paste0("lambda_",vapply(slopes,format,character(1),trim=TRUE,scientific=FALSE)))
names(a) <- c("gene","chrom","start","end","strand","lead_p","lead_junction","lead_variant",labels)
scores <- lapply(a[labels],as.numeric)
p.adjust.finite <- function(x) {
    out <- rep(NA_real_,length(x))
    out[!is.na(x)] <- stats::p.adjust(x[!is.na(x)],method="BH")
    out
}
q <- lapply(scores,p.adjust.finite)
raw <- lapply(seq_along(labels),function(i) {
    data.frame(input_row=seq_len(nrow(a)),a[seq_len(8L)],column=labels[i],raw_p=scores[[i]],bh_q=q[[i]],significant=ifelse(is.na(q[[i]]),NA,q[[i]]<=0.05),check.names=FALSE)
})
options(digits=17,scipen=99)
write.tsv <- function(x,file) write.table(x,file.path(args[2L],file),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
write.tsv(do.call(rbind,raw),"R-adjusted.tsv")
policies <- list(all_rows=seq_len(nrow(a)),unique_full_rows=which(!duplicated(a)),first_gene_row=which(!duplicated(a$gene)),last_gene_row=which(!duplicated(a$gene,fromLast=TRUE)))
result <- list()
for (policy in names(policies)) {
    use <- policies[[policy]]
    for (level in c(.01,.05,.10)) {
        for (i in seq_along(labels)) {
            x <- scores[[i]][use]
            adjusted <- p.adjust.finite(x)
            accepted <- which(adjusted<=level)
            result[[length(result)+1L]] <- data.frame(policy=policy,alpha=level,column=labels[i],tested_rows=sum(!is.na(x)),significant_rows=length(accepted),distinct_significant_genes=length(unique(a$gene[use[accepted]])),raw_zeros=sum(x==0,na.rm=TRUE))
        }
    }
}
write.tsv(do.call(rbind,result),"R-policy-summary.tsv")
writeLines(capture.output(sessionInfo()),file.path(args[2L],"R-session.txt"))
