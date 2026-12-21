# SPDX-License-Identifier: GPL-3.0-or-later
# Run via verify.py. All matrices and identifiers stay in temporary storage.
args <- commandArgs(trailingOnly=TRUE)
n <- 506L
if (args[1] == "panel") {
    dat <- read.delim(gzfile(args[2]), check.names=FALSE, quote="", comment.char="",
                      na.strings=character(), colClasses=c("character","NULL","NULL",rep("numeric",n)))
    stopifnot(nrow(dat)==58395L, ncol(dat)==n+1L, !anyDuplicated(dat$gene_id))
    samples <- names(dat)[-1]
    x <- as.matrix(dat[,-1])
    stopifnot(all(is.finite(x)))
    dispersion <- apply(x, 1L, mad, constant=1)
    best <- head(order(-dispersion,dat$gene_id,method="radix"),400)
    f <- read.delim("ranked/features.tsv", colClasses=c("integer","character","numeric"))
    stopifnot(identical(f$index,1:400), identical(f$gene_id,dat$gene_id[best]))
    err <- max(abs(f$mad-dispersion[best]))
    stopifnot(err < 1e-12)
    coords <- read.delim("ranked/results.tsv",colClasses=c("character","numeric","numeric"))
    stopifnot(identical(coords$obs_id,samples), all(is.finite(as.matrix(coords[,-1]))))
    writeBin(as.double(x[best,]), "panel.bin", endian="big")
    cat(sprintf("mad_error=%.17g\n",err))
} else {
    # Calibrate conditional entropy by solving for log precision independently.
    row.weights <- function(d,i) {
        v <- d[i,-i]
        v <- v-min(v)
        weights <- function(log.precision) {
            w <- exp(-v*exp(log.precision))
            w/sum(w)
        }
        residual <- function(z) {
            w <- weights(z)
            -sum(w[w>0]*log(w[w>0])) - log(10)
        }
        z <- uniroot(residual, c(-45,45), tol=1e-12)$root
        p <- numeric(n)
        p[-i] <- weights(z)
        p
    }
    x <- matrix(readBin("panel.bin","double",400*n,endian="big"),400,n)
    rho <- cor(x,method="spearman")
    prob <- file("affinities.bin","rb")
    coords <- as.matrix(read.delim("ranked/results.tsv")[,-1])
    q <- 1/(1+as.matrix(dist(coords))^2)
    diag(q) <- 0
    q <- q/sum(q)
    kl <- function(p) sum(p[p>0]*log(p[p>0]/q[p>0]))
    for (metric in c("spearman","chord")) {
        d <- if (metric=="spearman") (1-rho)^2 else 2*(1-rho)
        conditional <- vapply(seq_len(n),function(i) row.weights(d,i),numeric(n))
        reference <- (conditional+t(conditional))/(2*n)
        p <- matrix(readBin(prob,"double",n*n,endian="big"),n,n,byrow=TRUE)
        delta <- max(abs(p-reference))
        stopifnot(all(is.finite(p)),all(diag(p)==0),min(p)>=0,all(p==t(p)),
                  abs(sum(p)-1)<1e-12,delta<1e-8)
        cat(sprintf("%s_max_error=%.17g\n",metric,delta))
        if (metric=="spearman") {
            cat(sprintf("kl_java_p=%.17g\nkl_reference_p=%.17g\n",kl(p),kl(reference)))
        }
    }
    stopifnot(length(readBin(prob,"raw",1))==0)
    close(prob)
}
