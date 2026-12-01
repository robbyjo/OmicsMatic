# Execute the complete unchanged original source function on supplied full tables.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
source(args[[1L]], local=globalenv())
stopifnot(is.function(getTopHVGs))
set.seed(734028L)
cases <- list()
add <- function(variation, fdr, n=NULL, prop=NULL, var.threshold=0, fdr.threshold=NULL) {
    stats <- data.frame(bio=variation, FDR=fdr)
    rownames(stats) <- sprintf("gene.%d", seq_along(variation))
    result <- getTopHVGs(stats, n=n, prop=prop, var.threshold=var.threshold,
                         fdr.threshold=fdr.threshold, row.names=FALSE)
    named <- getTopHVGs(stats, n=n, prop=prop, var.threshold=var.threshold,
                        fdr.threshold=fdr.threshold, row.names=TRUE)
    stopifnot(identical(named, rownames(stats)[result]), !anyNA(result))
    cases[[length(cases)+1L]] <<- list(variation=variation, fdr=fdr, n=n, prop=prop,
        var.threshold=var.threshold, fdr.threshold=fdr.threshold, result=result)
}
for (size in c(0:12, 31L, 100L, 1001L)) {
    for (replicate in seq_len(128L)) {
        v <- sample(c(-Inf, -3, -1, -0, 0, 1, 2, 2, 3, Inf, NA_real_, NaN), size, replace=TRUE)
        f <- sample(c(-Inf, 0, .001, .04, .05, .06, .1, 1, Inf, NA_real_, NaN), size, replace=TRUE)
        if (replicate %% 5L == 0L) v <- rnorm(size)
        if (replicate %% 7L == 0L) f <- runif(size)
        ns <- list(NULL, -1000000L, -3L, -1L, 0L, 1L, 3L, 10L, 1000000L)
        ps <- list(NULL, -2, -.5, 0, .1, .25, .5, .75, 1, 1.5, 1000000)
        vs <- list(NULL, -Inf, -1, 0, 1, 2, Inf)
        fs <- list(NULL, -Inf, 0, .05, .1, 1, Inf)
        add(v, f, ns[[sample.int(length(ns),1L)]], ps[[sample.int(length(ps),1L)]],
            vs[[sample.int(length(vs),1L)]], fs[[sample.int(length(fs),1L)]])
    }
}
# Explicit half-way rounding and a proportion computed after both filters.
for (size in 0:20) for (prop in c(.25,.5,.75))
    add(seq_len(size), rep(.05,size), prop=prop, fdr.threshold=.05)
add(c(100,9,8,7,6,5,4,3,2,1), c(.06,.05,.04,.03,.02,NA,.2,.2,.2,.2),
    prop=.5, fdr.threshold=.05)
con <- file(args[[2L]], "wb")
writeBin(charToRaw("SCRANHVG"), con)
writeBin(as.integer(c(1L,length(cases))), con, size=4L, endian="little")
for (case in cases) {
    writeBin(as.integer(length(case$variation)), con, size=4L, endian="little")
    writeBin(as.integer(c(!is.null(case$n), if(is.null(case$n))0L else case$n)), con, size=4L, endian="little")
    params <- vapply(case[c("prop","var.threshold","fdr.threshold")],
        function(x) if(is.null(x))NaN else x, 0.0)
    writeBin(as.double(params), con, size=8L, endian="little")
    writeBin(as.double(case$variation), con, size=8L, endian="little")
    writeBin(as.double(case$fdr), con, size=8L, endian="little")
    writeBin(as.integer(c(length(case$result),case$result)), con, size=4L, endian="little")
}
close(con)
cat("ORIGINAL_SCRAN_HVG_COMPLETE_CASES",length(cases),"\n")
cat("ORIGINAL_SCRAN_HVG_COMPLETE_INPUT_ROWS",sum(vapply(cases,function(x)length(x$variation),0L)),"\n")
cat("ORIGINAL_SCRAN_HVG_SELECTED_ROWS",sum(vapply(cases,function(x)length(x$result),0L)),"\n")
