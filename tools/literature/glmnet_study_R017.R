# Run one source-defined alpha search per repetition and keep a restartable RNG trace.
# The published study invoked other fits before these two endpoints. The new runs
# seed each endpoint independently and therefore do not purport to recover its folds.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a) %in% c(4L,5L), a[2] %in% c("binomial","gaussian"))
root <- normalizePath(a[1])
family <- a[2]
replicates <- as.integer(a[3])
target <- a[4]
if (!dir.exists(target)) dir.create(target, recursive=TRUE)
suppressPackageStartupMessages(library(Matrix))
suppressPackageStartupMessages(library(glmnet))
source(file.path(root, "R017-EN_functions.R"))
tab <- read.delim(gzfile(file.path(root, "data/R017-public-design.tsv.gz")), check.names=FALSE)
y <- tab[[if (family=="binomial") 1L else 2L]]
x <- Matrix(as.matrix(tab[,-(1:2)]), sparse=TRUE)
rm(tab)
stopifnot(nrow(x)==12925L, ncol(x)==600L, sum(colSums(x)>=5)==498L)
set.seed(42)
if (length(a)==5L) {
    preceding <- as.integer(a[5])
    stopifnot(preceding==if (family=="binomial") 9L else 11L)
    for (k in seq_len(preceding * 10L * 9L))
        invisible(sample(rep(seq_len(10L), length.out=nrow(x))))
}
for (i in seq_len(replicates)) {
    path <- file.path(target,sprintf("rep-%02d.rds",i))
    if (file.exists(path)) {
        cached <- readRDS(path)
        stopifnot(cached$version==as.character(packageVersion("glmnet")))
        .Random.seed <- cached$rng
        next
    }
    start <- proc.time()
    result <- ENanalysis(y, x, n.rep=1, type_regression=family)
    value <- list(coef=result$coeff.matrix[,1], alpha=as.numeric(result$alpha),
                  deviance_ratio=result$mcfadden_r2, seconds=unname((proc.time()-start)["elapsed"]),
                  version=as.character(packageVersion("glmnet")), rng=.Random.seed)
    saveRDS(value,paste0(path,".tmp"))
    stopifnot(file.rename(paste0(path,".tmp"),path))
    cat(sprintf("Completed %s repetition %d in %.1f s; alpha=%.1f\n",family,i,value$seconds,value$alpha))
}
records <- lapply(seq_len(replicates),function(i) readRDS(file.path(target,sprintf("rep-%02d.rds",i))))
betas <- do.call(cbind,lapply(records, "[[", "coef"))
rownames(betas) <- colnames(x)[colSums(x) >= 5]
stopifnot(nrow(betas) == 498L)
summary <- data.frame(feature=rownames(betas), mean=rowMeans(betas), selected=rowSums(betas!=0),
                      check.names=FALSE)
write.table(summary,file.path(target,"coefficient-summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(data.frame(rep=seq_along(records),alpha=sapply(records,"[[","alpha"),
                       elapsed_seconds=sapply(records,"[[","seconds"),
                       version=sapply(records,"[[","version")),
            file.path(target,"runs.tsv"),sep="\t",quote=FALSE,row.names=FALSE)

repeated <- data.frame("repeat"=rep(seq_len(replicates), each=nrow(betas)),
                       term=rep(rownames(betas), replicates), coefficient=as.vector(betas),
                       check.names=FALSE)
options(digits=17)
write.table(repeated,file.path(target,"replicate-coefficients.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
