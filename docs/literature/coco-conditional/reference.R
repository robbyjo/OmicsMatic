# Run the authors' selection block on synthetic, already prepared tissue-gene data.
args <- commandArgs(TRUE)
directory <- args[[1]]
stopifnot(requireNamespace("tibble",quietly=TRUE))
options(digits=17)
for (name in c("prep_dataset_coco.R","conditional_algebra.R","get_betas.R","stepwise_run.R"))
    source(file.path(directory,name))
script <- readLines(file.path(directory,"5.stepwise.conditional.R"),warn=FALSE)
start <- grep("^  to.remove = apply",script)
end <- grep("^  gene_stats_cond\\$Adjusted_OR",script)
stopifnot(length(start)==1,length(end)==1)
block <- parse(text=script[start:end])
predict <- function(summary, avg_correlation_matrix) {
    summary <- tibble::as_tibble(summary)
    eval(block)
    x <- stepwise_cond_results$stepwise_summary
    x$step <- seq_len(nrow(x))
    matched <- match(x$rsid,gene_stats_cond$rsid)
    x$Adjusted_Beta <- gene_stats_cond$Adjusted_Beta[matched]
    x$Adjusted_OR <- gene_stats_cond$Adjusted_OR[matched]
    x
}
stats <- read.delim("stats.tsv",check.names=FALSE)
results <- lapply(unique(stats$Region),function(region) {
    sub <- subset(stats,Region==region)
    sub$Region <- NULL
    sub$af <- sub$pos <- 0
    if (nrow(sub)==1) {
        x <- with(sub,data.frame(rsid=ID,pos=0,beta_old=beta,se_old=SE,z_old=beta/SE,p_old=p,
            beta_new=beta,se_new=SE,z_new=beta/SE,p_new=p,step=1,
            Adjusted_Beta=beta*sqrt(GVAR),Adjusted_OR=exp(beta*sqrt(GVAR))))
    } else {
        a <- read.delim(paste0(region,".tsv"),check.names=FALSE,row.names=1)
        x <- predict(sub,as.matrix(a))
    }
    x$Region <- region
    x
})
joined <- do.call(rbind,results)
joined$p_new.adjusted <- p.adjust(joined$p_new,method="BH")
write.table(joined,"expected.tsv",quote=FALSE,sep="\t",row.names=FALSE)
writeLines(c(R.version.string,paste("tibble",packageVersion("tibble"))),"versions.txt")
