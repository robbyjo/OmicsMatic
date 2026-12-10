# Invoke the pinned original TEMR package and serialize the values it actually returns.
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=5L) stop("Expected private library, matrix directory, output directory, method, seed")
library_dir <- normalizePath(args[[1L]], mustWork=TRUE)
input_dir <- args[[2L]]
out_dir <- args[[3L]]
method <- args[[4L]]
seed <- args[[5L]]
.libPaths(c(library_dir,.libPaths()))
options(digits=17)
skip <- function(msg) { message(msg); quit(status=3L) }
if (!requireNamespace("MASS",quietly=TRUE) || !requireNamespace("stats4",quietly=TRUE))
    skip("Install R with MASS and stats4, then rerun the private TEMR installer.")
if (!requireNamespace("TEMR",lib.loc=library_dir,quietly=TRUE) ||
    as.character(packageVersion("TEMR",lib.loc=library_dir))!="0.1.0")
    skip("Restore the pinned TEMR 0.1.0 library with install_original.py.")
runtime <- data.frame(component=c("R","TEMR","MASS","stats4"),
                      version=c(as.character(getRversion()),"0.1.0",as.character(packageVersion("MASS")),
                                as.character(packageVersion("stats4"))))
write.table(runtime,file.path(out_dir,"runtime.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
read_matrix <- function(file) {
    d <- read.delim(file.path(input_dir,file),check.names=FALSE,colClasses="character",na.strings=character(),
                    quote="",comment.char="")
    m <- as.matrix(d[-1L])
    storage.mode(m) <- "double"
    rownames(m) <- d[[1L]]
    m
}
bx <- read_matrix("beta-x.tsv")
by <- read_matrix("beta-y.tsv")
sx <- read_matrix("se-x.tsv")
sy <- read_matrix("se-y.tsv")
rho <- if (file.exists(file.path(input_dir,"rho.tsv"))) read_matrix("rho.tsv") else NULL
if (seed!="none") set.seed(as.integer(seed))
captured <- character()
result <- tryCatch(withCallingHandlers(TEMR::TEMR(bx,by,sx,sy,rho,method),
    warning=function(w) {
        captured <<- unique(c(captured,conditionMessage(w)))
        invokeRestart("muffleWarning")
    }),error=function(e) e)
if (length(captured)>0L) writeLines(gsub("[\r\n]+"," ",captured),file.path(out_dir,"upstream-warnings.txt"))
if (inherits(result,"error")) {
    message("Original TEMR error: ",conditionMessage(result))
    quit(status=2L)
}
targets <- colnames(bx)[-ncol(bx)]
stopifnot(identical(names(result$resultall),targets))
fmt <- function(x) sprintf("%.17g",as.numeric(x))
trows <- do.call(rbind,lapply(targets,function(target) {
    row <- result$resultall[[target]]
    data.frame(population=target,beta=fmt(row$beta),stat=fmt(row$stat),p_value=fmt(row$pvalue),
               stringsAsFactors=FALSE)
}))
pieces <- list(IVW=result$betaXY_IVW,Egger=result$betaXY_Egger,Final=result$betaXY_Final)
estimates <- do.call(rbind,lapply(names(pieces),function(method) {
    m <- pieces[[method]]
    stopifnot(identical(rownames(m),colnames(bx)), ncol(m)==4L)
    data.frame(population=rownames(m),method=method,beta=fmt(m[,1L]),se=fmt(m[,2L]),
               statistic=fmt(m[,3L]),p_value=fmt(m[,4L]),stringsAsFactors=FALSE)
}))
write.table(trows,file.path(out_dir,"temr.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
write.table(estimates,file.path(out_dir,"population-estimates.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
saveRDS(result,file.path(out_dir,"original.rds"),version=3)
