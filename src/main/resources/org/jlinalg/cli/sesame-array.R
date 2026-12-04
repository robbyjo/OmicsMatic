args <- commandArgs(trailingOnly=TRUE)
lib <- args[1]
if (nzchar(lib)) .libPaths(c(normalizePath(lib, mustWork=TRUE), .libPaths()))
skip <- function(message) {
    message("SKIPPED. ", message)
    quit(status=3L)
}
versions <- c(sesame="1.12.9", sesameData="1.12.0")
for (pkg in names(versions)) {
    if (!requireNamespace(pkg, quietly=TRUE) ||
        as.character(packageVersion(pkg)) != versions[[pkg]])
        skip(paste("Install", pkg, versions[[pkg]], "and select it with --r-library."))
}
suppressPackageStartupMessages(library(sesame))
map <- sesameData::sesameDataList()
load.resource <- function(n) {
    env <- new.env(parent=emptyenv())
    obj <- load(file.path(args[2], paste0(n, ".rda")), env)
    stopifnot(identical(obj,n), sum(map$Title == n) == 1L)
    assign(map$EHID[match(n,map$Title)], env[[n]], envir=sesameData:::cacheEnv)
    env[[n]]
}
resources <- c("MM285.address","MM285.probeInfo","genomeInfo.mm10","idatSignature","probeIDSignature")
for (n in resources) load.resource(n)
read.sheet <- function(path) read.delim(path, check.names=FALSE, colClasses="character", quote="", comment.char="", na.strings=NULL)
tab <- read.sheet(args[3])
dest <- args[4]
groups <- if (nzchar(args[5])) read.sheet(args[5]) else NULL
seed <- as.integer(args[6])
write.tsv <- function(x, path, ...) write.table(x, path, sep="\t", quote=FALSE, row.names=FALSE, ...)
write.gz <- function(x, name) {
    con <- gzfile(file.path(dest,name),"wt")
    on.exit(close(con))
    write.tsv(x,con)
}
options(digits=17)
qc <- vector("list",nrow(tab))
signals <- new.env(parent=emptyenv())
for (i in seq_len(nrow(tab))) {
    id <- tab$sample[i]
    prefix <- tab$prefix[i]
    sdf <- readIDATpair(prefix)
    if (!identical(as.character(attr(sdf,"platform")),"MM285")) stop("Expected an MM285 array for ",id)
    metrics <- sesameQC(sdf)
    beta <- openSesame(prefix)
    stopifnot(length(beta)==metrics$num_probes,!is.null(names(beta)),!anyDuplicated(names(beta)))
    stem <- sprintf("S%04d",i)
    saveRDS(list(qc=metrics,beta=beta),file.path(dest,paste0(stem,".rds")))
    write.gz(data.frame(probe=names(beta),beta=unname(beta)),paste0(stem,".betas.tsv.gz"))
    qc[[i]] <- data.frame(sample=id,as.list(unclass(metrics)),check.names=FALSE)
    if (id %in% c(groups$target,groups$control)) signals[[id]] <- totalIntensities(sdf)
}
write.tsv(do.call(rbind,qc),file.path(dest,"qc.tsv"))
write.tsv(data.frame(sample=tab$sample,stem=sprintf("S%04d",seq_len(nrow(tab)))),file.path(dest,"samples.tsv"))
if (!is.null(groups)) {
    annotation <- load.resource("MM285.probeInfo")$mapped.probes.mm10
    genome <- load.resource("genomeInfo.mm10")
    for (id in unique(groups$target)) {
        target <- signals[[id]]
        controls <- groups$control[groups$target==id]
        ids <- intersect(names(annotation),names(target))
        denominator <- Reduce(`+`,lapply(controls,function(x) signals[[x]][ids])) / length(controls)
        ratio <- setNames(rep(NA_real_,length(ids)),ids)
        good <- is.finite(target[ids]) & target[ids]>0 & is.finite(denominator) & denominator>0
        ratio[good] <- log2(target[ids][good]/denominator[good])
        coords <- annotation[ids]
        bins <- sesame:::getBinCoordinates(genome$seqInfo,genome$gapInfo,coords)
        values <- sesame:::binSignals(ratio,bins,coords)
        set.seed(seed)
        segments <- sesame:::segmentBins(values,bins)
        stem <- sprintf("S%04d",match(id,tab$sample))
        saveRDS(list(probes=ratio,bins=bins,signals=values,segments=segments),file.path(dest,paste0(stem,".cn.rds")))
        write.tsv(segments,file.path(dest,paste0(stem,".segments.tsv")))
    }
}
writeLines(capture.output(sessionInfo()),file.path(dest,"session.txt"))
