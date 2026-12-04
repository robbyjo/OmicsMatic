# Original study-era scds methods. One isolated sample and one RNG stream per process.
args <- commandArgs(trailingOnly=TRUE)
root <- args[[1]]
method <- args[[2]]
top <- as.integer(args[[3]])
bin <- as.numeric(args[[4]])
calls <- args[[5]]
rounds <- if(args[[6]] == "tune") "tune" else as.integer(args[[6]])
seed <- as.integer(args[[7]])
srat <- as.numeric(args[[8]])
needed <- c(scds="1.18.0", xgboost="1.7.6.1")
for(pkg in names(needed)) {
    if(!requireNamespace(pkg,quietly=TRUE) || as.character(packageVersion(pkg)) != needed[[pkg]]) {
        message("Required runtime package: ",pkg," ",needed[[pkg]])
        quit(status=3L)
    }
}
suppressPackageStartupMessages(library(SingleCellExperiment))
options(digits=17, warn=1)
counts <- as(Matrix::readMM(file.path(root,"input","matrix.mtx")), "CsparseMatrix")
ids <- readLines(file.path(root,"input","barcodes.tsv"),warn=FALSE)
genes <- read.delim(file.path(root,"input","features.tsv"),header=FALSE,quote="",comment.char="",colClasses="character")
dimnames(counts) <- list(genes[[1]],ids)
sce <- SingleCellExperiment(assays=list(counts=counts))
set.seed(seed)
estimate <- identical(calls,"estimate")
if(method == "cxds") {
    sce <- scds::cxds(sce, ntop=top, binThresh=bin, estNdbl=estimate)
} else if(method == "bcds") {
    sce <- scds::bcds(sce, ntop=top, srat=srat, nmax=rounds, estNdbl=estimate)
} else {
    sce <- scds::cxds_bcds_hybrid(sce,cxdsArgs=list(ntop=top,binThresh=bin),
        bcdsArgs=list(ntop=top,srat=srat,nmax=rounds),estNdbl=estimate)
}
getScore <- function(name) {
    x <- colData(sce)[[paste0(name,"_score")]]
    if(is.null(x)) return(rep(NA_real_,length(ids)))
    if(length(x)!=length(ids) || any(!is.finite(x))) stop("Nonfinite or incomplete ",name," scores")
    as.numeric(x)
}
values <- data.frame(cell=ids,cxds=getScore("cxds"),bcds=getScore("bcds"),hybrid=getScore("hybrid"),
                     call=if(estimate) colData(sce)[[paste0(method,"_call")]] else NA)
if(estimate) {
    stopifnot(is.logical(values$call),!anyNA(values$call))
    tab <- metadata(sce)[[method]]$ndbl
    stopifnot(all(c("number","threshold","fnr") %in% colnames(tab)), "balanced" %in% rownames(tab))
    write.table(data.frame(criterion=rownames(tab),tab),file.path(root,"thresholds.tsv"),
                sep="\t",row.names=FALSE,quote=FALSE)
}
write.table(values,file.path(root,"upstream.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(capture.output(sessionInfo()), file.path(root,"session.txt"))
