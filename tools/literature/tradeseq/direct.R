# Independent calls to the original packages on the exact materialized inputs.
args <- commandArgs(trailingOnly=TRUE)
folder <- args[1]; profile <- args[2]; output <- args[3]
stopifnot(dir.create(output))
suppressPackageStartupMessages(library(tradeSeq))
counts <- as.matrix(Matrix::readMM(file.path(folder,"counts.mtx")))
dimnames(counts) <- list(readLines(file.path(folder,"genes.txt")),readLines(file.path(folder,"cells.txt")))
read.axis <- function(f) as.matrix(read.delim(file.path(folder,f),row.names=1L,check.names=FALSE))
t <- read.axis("time.tsv"); weights <- read.axis("weights.tsv")
set.seed(7)
old <- profile=="commot-receiver"
stopifnot(as.character(packageVersion("tradeSeq"))==if(old) "1.0.1" else "1.16.0")
if (old) {
    fit <- fitGAM(counts=counts,pseudotime=t[,1],cellWeights=weights[,1],nknots=6,verbose=FALSE)
    stats <- as.data.frame(associationTest(fit,global=FALSE,lineage=TRUE))
} else {
    fit <- fitGAM(counts=counts,pseudotime=t,cellWeights=weights,nknots=if (profile=="trajectory") 6 else 5,
                  parallel=FALSE,verbose=FALSE)
    stats <- as.data.frame(associationTest(fit,lineages=profile=="trajectory"))
}
saveRDS(stats,file.path(output,"statistics.rds"))
if (old) {
    stats$waldStat_1[is.nan(stats$waldStat_1)] <- 0
    stats$df_1[is.nan(stats$df_1)] <- 0
    stats$pvalue_1[is.nan(stats$pvalue_1)] <- 1
    sig <- na.omit(stats[stats$pvalue_1<=0.05,,drop=FALSE])
    genes <- rownames(sig)[order(sig$waldStat_1,decreasing=TRUE)]
    if (length(genes)>2) {
        n <- min(50L,length(genes))
        # The public adapter starts its separate smoothing stage from the configured seed.
        set.seed(7)
        if (n<50) cl <- clusterExpressionPatterns(fit,nPoints=n,verbose=FALSE,genes=genes,nReducedDims=as.integer(n/2),
                                                   minSizes=2,k0s=4:5,alphas=0.1)
        else cl <- clusterExpressionPatterns(fit,nPoints=n,verbose=FALSE,genes=genes,k0s=4:5,alphas=0.1)
        saveRDS(cl$yhatScaled,file.path(output,"curves.rds"))
    }
} else if (profile=="fallopian-axis") {
    keep <- which(stats$pvalue<.001 & stats$meanLogFC>.5 & stats$waldStat>80)
    genes <- rownames(stats)[keep[order(stats$waldStat[keep],decreasing=TRUE)]]
    if (length(genes)) saveRDS(predictSmooth(models=fit,gene=genes,nPoints=100,tidy=FALSE),file.path(output,"curves.rds"))
} else genes <- rownames(stats)[is.finite(stats$pvalue)&is.finite(stats$waldStat)]
writeLines(genes,file.path(output,"selected-genes.txt"))
