# SPDX-License-Identifier: GPL-3.0-or-later
# Called by verify.py after checking all source digests.
argv <- commandArgs(trailingOnly=TRUE)
ref <- function(name) file.path(argv[1],name)
if (argv[2]=="model") {
    e <- new.env(parent=emptyenv())
    stopifnot(identical(load("model.RData",envir=e),"ret.out"))
    m <- e$ret.out
    panel <- read.table(ref("panel.tsv"),quote="",comment.char="",header=FALSE)$V2
    stopifnot(identical(m$trait.names,make.names(panel)),sum(panel!=m$trait.names)==6,
              identical(dim(m$V),c(137L,58L)),identical(dim(m$U),c(41259L,58L)),
              !any(vapply(m,function(a) identical(dim(a),c(137L,137L)),logical(1))))
    cat("model_order_verified=137\n")
    quit(save="no")
}
library(data.table)
source(ref("reader.R"))
source(ref("decorrelation.R"))
readtsv <- function(path) read.delim(path,check.names=FALSE,quote="",comment.char="",na.strings=character())
traits <- readtsv("traits.tsv")
fits <- readtsv("diagnostics.tsv")
names.original <- traits$trait
traits$trait <- make.names(traits$trait)
stopifnot(!anyDuplicated(traits$trait))
n <- nrow(traits)
matrix.input <- function(values,diagonal) {
    i <- match(fits$trait1,names.original)
    j <- match(fits$trait2,names.original)
    keep <- !is.na(i) & !is.na(j)
    z <- matrix(NA_real_,n,n,dimnames=list(traits$trait,traits$trait))
    z[cbind(i[keep],j[keep])] <- values[keep]
    missing <- is.na(z)
    z[missing] <- t(z)[missing]
    diag(z) <- diagonal
    stopifnot(all(is.finite(z)))
    z
}
read.matrix <- function(file) {
    d <- readtsv(file)
    stopifnot(identical(d$trait,names.original),identical(names(d)[-1],names.original))
    unname(as.matrix(d[,-1]))
}
check <- function(key,x,y,tol=1e-11) {
    stopifnot(identical(dim(x),dim(y)),length(x)==length(y))
    delta <- max(abs(x-y))
    if (!is.finite(delta) || delta>tol) stop(key," discrepancy ",delta)
    cat(sprintf("%s=%.17g\n",key,delta))
}
v <- fits$gcov_intercept
s <- fits$gcov_intercept_se
if (argv[2]=="screen") {
    p <- 2*pnorm(abs(v/s),lower.tail=FALSE)
    q <- p.adjust(p,method="fdr")
    filtered <- readtsv("fit/screening.tsv")
    check("p_error",filtered$two_sided_p,p)
    check("q_error",filtered$bh_q,q)
    v[q>0.05] <- 0
    v[(v-1.96*s<0)&(v+1.96*s>0)] <- 0
    check("filter_error",filtered$filtered_intercept,v)
}
# Use the unmodified archived handler with strictly aligned rows and columns.
c0 <- matrix.input(v,1)
se <- matrix.input(s,0)
write.table(c0,"c.txt",quote=FALSE,row.names=FALSE)
write.table(se,"s.txt",quote=FALSE,row.names=FALSE)
write.table(traits,"sd.txt",quote=FALSE,row.names=FALSE,col.names=FALSE)
settings <- list(covar_matrix="c.txt",covar_se_matrix="s.txt",sample_sd="sd.txt",
                 output="r",block_covar=.2,WLgamma="Strimmer")
result <- SampleOverlapCovarHandler(settings,traits$trait,matrix(0,1,n))
scaled <- as.matrix(read.table("r_scaledCovarMatrix.txt",header=TRUE,check.names=FALSE))
rownames(scaled) <- colnames(scaled)
blocked <- blockifyCovarianceMatrix(create_blocks(scaled,.2),scaled)
check("scaled_error",read.matrix("fit/scaled.tsv"),scaled)
check("blocked_error",read.matrix("fit/blocked.tsv"),blocked)
check("adjusted_error",read.matrix("fit/adjusted.tsv"),result$C)
check("whitener_error",read.matrix("fit/whitener.tsv"),result$W_c)
unscaled <- se / outer(traits$sample_sd,traits$sample_sd)
unscaled[blocked==0] <- 0
diag(blocked) <- 0
gamma <- sum(unscaled^2)/sum(blocked^2)
check("gamma_error",readtsv("fit/summary.tsv")$gamma,gamma)
cat("source_verified=1\n")
