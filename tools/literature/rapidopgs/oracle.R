# Run in compare.py's private working directory using only verified source archives.
library(data.table)
setDTthreads(1)
if (nzchar(Sys.getenv("RAPIDO_LIB"))) .libPaths(c(.libPaths(), Sys.getenv("RAPIDO_LIB")))
suppressPackageStartupMessages(library(GenomicRanges))
source("rapfunc.R")
emit <- function(x, tag) {
    stopifnot(nrow(x) > 0)
    keep <- intersect(c("SNPID","ALT","ld.block","ppi","weight","sdY"), names(x))
    out <- copy(x[, ..keep])
    for (k in intersect(keep, c("ppi","weight","sdY"))) set(out, j=k, value=sprintf("%.17g", out[[k]]))
    fwrite(out, paste0(tag, ".expected"), quote=FALSE, sep="\t", na="NA")
}

legacy <- Sys.getenv("RAPIDO_VERSION") == "2.2.0"
if (!legacy) {
    load("EUR_ld.blocks19.rda")
    load("EUR_ld.blocks38.rda")
    code <- parse(file="wrapper.R")
    stopifnot(identical(code[[1]], quote(library("RapidoPGS"))), length(commandArgs(TRUE)) == 5L)
    # Package functions and data were loaded above. Preserve the paper's real argument parser.
    for (expr in as.list(code)[-1]) eval(expr, envir=.GlobalEnv)
    emit(full_PGS, outName)
}
if (legacy || outName == "A.score") {
    writeLines(c(R.version.string, sapply(c("data.table","GenomicRanges","IRanges","S4Vectors"),
        function(pkg) paste(pkg, as.character(packageVersion(pkg))))), "runtime.txt")
    x <- data.table(SNPID=letters[1:8], CHR=1L, BP=c(10582,10583,12009,1892606,1892607,1892608,2250000,2320000),
        REF="A", ALT="C", ALT_FREQ=seq(.1,.8,.1), BETA=c(.03,-.08,.2,.03,.5,-.45,.07,.1),
        SE=c(.1,.04,.05,.08,.1,.07,.04,.03), N=seq(500,1200,100), ld.block=c(1,1,1,1,2,2,2,3))
    fwrite(x, "direct.tsv", quote=FALSE, sep="\t")
    emit(rapidopgs_single(x, trait="quant", N=900), "scalar")
    partial <- copy(x)
    partial$N[1] <- NA_integer_
    fwrite(partial, "partial.tsv", quote=FALSE, sep="\t", na="NA")
    emit(rapidopgs_single(partial, trait="quant", N="N"), "partial")
    emit(rapidopgs_single(x, trait="quant", N="N", pi_i=.07, sd.prior=.18, filt_threshold=1e-4), "column")
    emit(rapidopgs_single(x, trait="cc", pi_i=.03, sd.prior=.18, filt_threshold=4), "top")
    emit(rapidopgs_single(x, trait="cc", filt_threshold=.0001, recalc=FALSE), "fixed")
    if (exists("sd.prior.est")) {
        dup <- rbind(x, copy(x[1])[, SE:=0.75])
        fwrite(dup, "dup.tsv", quote=FALSE, sep="\t")
        writeLines(sprintf("%.17g", sd.prior.est(dup, h2=.3, N="N", pi_i=.02)), "prior.expected")
    }
    if (!legacy) {
        x[, ld.block:=NULL]
        fwrite(x, "edges.tsv", quote=FALSE, sep="\t")
        emit(rapidopgs_single(x, trait="quant", N="N"), "edges")
        for (build in c("19","38")) {
            d <- as.data.table(get(load(paste0("michailidou", build, ".rda"))))
            stopifnot(nrow(d)==100000)
            fwrite(d, paste0("input",build,".tsv"), quote=FALSE, sep="\t", na="NA")
            emit(rapidopgs_single(d, trait="cc", build=paste0("hg",build)), paste0("full",build))
        }
    }
}
