# SPDX-License-Identifier: GPL-3.0-or-later
# Run the original Zhang GENESIS function with Fu's extended reference.
# Arguments: reference folder, height file, region, S2 total, new output.
# Optionally append the path to a GENESIS source directory and a compiled
# GENESIS library, using unmodified Rcpp exports instead of an installed package.
args <- commandArgs(trailingOnly=TRUE)
if (!(length(args) %in% c(5,7))) stop("Supply REFS STATS REGION N NEW [UPSTREAM LIBRARY]")
options(digits=17)
library(Rcpp)
library(RcppArmadillo)
library(doParallel)
library(foreach)
region <- args[3]
stopifnot(region %in% c("X","autosome"))
M <- if (region=="X") 38231L else 1070777L
N <- as.integer(args[4])
stopifnot(is.finite(N), N>0)
if (file.exists(args[5])) stop("Supply a new output directory")

# Use a private environment to bind data() to the exact study RData objects
# and close any parallel cluster when finished. The original fit is unchanged.
if (length(args)==7L) {
    dyn.load(args[7])
    ref <- new.env(parent=globalenv())
    for (f in c("RcppExports.R","preprocessing.R","genesis.R"))
        sys.source(file.path(args[6],"R",f),envir=ref)
} else {
    ns <- asNamespace("GENESIS")
    if (!exists("genesis",ns,inherits=FALSE) || packageVersion("GENESIS")!="1.0")
        stop("Install Zhang's GENESIS 1.0, not the Bioconductor package")
    ref <- new.env(parent=ns)
    for (name in c("genesis","preprocessing")) {
        fun <- get(name,ns,inherits=FALSE)
        environment(fun) <- ref
        assign(name,fun,envir=ref)
    }
}
ref$data <- function(...,list=character()) {
    key <- if (length(list)) list else as.character(substitute(...))
    obj <- switch(key, "w_hm3.noMHC.snplist"="w_hm3.noMHC.snplist",
                  "LDwindow1MB_cutoff0.1"="dataLD",stop("Unexpected reference"))
    loaded <- load(file.path(args[1],paste0(key,".RData")),envir=ref)
    stopifnot(identical(loaded,obj))
    invisible(loaded)
}

# This is the explicitly labelled sensitivity run. N is constant across the
# region, so filtering the input by the external LD IDs preserves Q90(N).
run <- function() {
    cl <- NULL
    ref$makeCluster <- function(...) { cl <<- parallel::makeCluster(...); cl }
    on.exit(if (!is.null(cl)) parallel::stopCluster(cl))
    con <- gzfile(args[2],"rt")
    d <- read.delim(con,stringsAsFactors=FALSE,check.names=FALSE,quote="",comment.char="",
                    colClasses=c("character","integer","integer","numeric","numeric"))
    close(con)
    d <- d[if (region=="X") d$CHR==23L else d$CHR %in% 1:22,]
    stats <- data.frame(snp=d$SNP,z=d$BETA/d$SE,n=N)
    stopifnot(nrow(stats)>1, all(is.finite(stats$z)))
    ref$genesis(stats,filter=TRUE,modelcomponents=2,cores=2,LDcutoff=0.1,
                LDwindow=1,c0=10,M=M,qqplot=FALSE,summaryGWASdata.save=TRUE)
}
fit <- run()
stopifnot(nrow(ref$dataLD)==1109008L, nrow(ref$w_hm3.noMHC.snplist)==1253232L)
v <- fit$estimates
p <- as.numeric(v[[4]])
covar <- v[[6]]
g <- c(M*p[2],M*p[1],0)
result <- data.frame(M=M,K=nrow(fit$summaryGWASdata), pi=p[1],pi_se=sqrt(covar[1,1]),
                     sigma2=p[2],sigma2_se=sqrt(covar[2,2]),a=p[3],a_se=sqrt(covar[3,3]),
                     h2=M*p[1]*p[2],h2_se=sqrt(drop(t(g)%*%covar%*%g)),
                     n_causal=M*p[1],n_causal_se=M*sqrt(covar[1,1]),
                     llk=v[[7]],ds=v[[8]]$ds,bic=v[[8]]$BIC,c0=v[["c0"]],check.names=FALSE)
stopifnot(nrow(result)==1L,ncol(result)==16L)
if (!dir.create(args[5])) stop("Supply a new output directory")
emit <- function(x,name) write.table(x,file.path(args[5],name),sep="\t",quote=FALSE,row.names=FALSE)
emit(result,"estimates.tsv")
mat <- function(key,x) data.frame(matrix=key,row=1:3,pi=x[,1],sigma2=x[,2],a=x[,3])
emit(rbind(mat("information",v[[8]][["Information matrix"]]),mat("J",v[[8]]$J),
           mat("covariance",covar)),"matrices.tsv")
writeLines(as.character(fit$summaryGWASdata$SNP),file.path(args[5],"snps.txt"))
print(result)
