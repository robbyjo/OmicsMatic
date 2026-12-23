# SPDX-License-Identifier: GPL-3.0-or-later
# Fit the independent reference on the Java outputs. Never edit source Z scores.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 3L) stop("Supply locus directory, n, and an optional R library path.")
if (nzchar(args[3])) .libPaths(c(args[3],.libPaths()))
if (!requireNamespace("susieR",quietly=TRUE)) {
    message("SKIP3. Install susieR and provide its library directory.")
    quit(status=3)
}
setwd(args[1])
n <- as.integer(args[2])
v <- read.delim("variants.tsv",stringsAsFactors=FALSE)
k <- nrow(v)
stopifnot(identical(v$variant_id,readLines("ld.unphased.vcor1.bin.vars")))
ld <- matrix(readBin("ld.unphased.vcor1.bin","double",n=k*k,size=8,endian="little"),k,k,byrow=TRUE)
stopifnot(isSymmetric(ld),all(diag(ld)==1),all(is.finite(ld)))
set.seed(1)
options(digits=17)
s <- susieR::estimate_s_rss(v$z,ld,n=n,r_tol=1e-8,method="null-mle")
warnings_seen <- character()
fit <- withCallingHandlers(
    susieR::susie_rss(z=v$z,R=ld,n=n,L=10,coverage=0.95),
    warning=function(w) {
        warnings_seen <<- c(warnings_seen,conditionMessage(w))
        invokeRestart("muffleWarning")
    })
save_tab <- function(x,path) write.table(x,path,sep="\t",quote=FALSE,row.names=FALSE)
save_tab(data.frame(reference=as.character(packageVersion("susieR")),s=s,
                    converged=fit$converged,iterations=fit$niter),"reference.tsv")
writeLines(warnings_seen,"warnings.txt")
save_tab(data.frame(variant_id=v$variant_id,pip=fit$pip),"posterior.tsv")
cs <- fit$sets$cs
membership <- data.frame(set=character(),variant_id=character(),coverage=double())
for (i in seq_along(cs)) {
    membership <- rbind(membership,data.frame(set=names(cs)[i],variant_id=v$variant_id[cs[[i]]],
                                              coverage=fit$sets$coverage[i]))
}
save_tab(membership,"sets.tsv")
