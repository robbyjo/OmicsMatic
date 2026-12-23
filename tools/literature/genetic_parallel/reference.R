# SPDX-License-Identifier: GPL-3.0-or-later
# Independent replay from the public GenomicSEM object and Java standard normals.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
data <- new.env(parent=emptyenv())
key <- load(args[1], envir=data)
stopifnot(identical(key, "LDSCoutput_risk_taking"))
fit <- data[[key]]
S <- fit$S_Stand
n <- ncol(S)
m <- n*(n+1)/2
library(gdata)
library(matrixStats)
library(psych)
library(Matrix)
library(MASS)
options(digits=17)
spectrum <- function(x, fa) {
    if (!fa) return(eigen(x, symmetric=TRUE)$values)
    corrected <- nearPD(x,corr=TRUE)
    stopifnot(corrected$converged)
    psych::fa(as.matrix(corrected$mat), fm="minres", nfactors=1, SMC=FALSE,
              warnings=FALSE, rotate="none")$values
}
unpack <- function(v) {
    a <- matrix(0,n,n)
    lowerTriangle(a,diag=TRUE) <- v
    a[upper.tri(a)] <- t(a)[upper.tri(a)]
    a
}
read <- function(file) read.delim(file.path(args[2],file),check.names=FALSE)
summary <- read("summary.tsv")
fa <- summary$method=="fa"
V <- if (summary$covariance=="diagonal") diag(diag(fit$V_Stand)) else fit$V_Stand
z <- as.matrix(read("normals.tsv"))
stopifnot(nrow(z)==1000L, ncol(z)==m, summary$replicates==nrow(z), summary$percentile==.95)
d <- eigen(V,symmetric=TRUE)
root <- d$vectors %*% diag(sqrt(d$values)) %*% t(d$vectors)
stopifnot(max(abs(root%*%root-V))<1e-14)
mu <- lowerTriangle(diag(n),diag=TRUE)
draws <- sweep(root %*% t(z),1,mu,"+")
observed <- spectrum(S,fa)
spectra <- apply(draws,2,function(x) spectrum(unpack(x),fa))
rebuilt <- spectra
input_error <- 0
if (fa) {
    exact <- as.matrix(read.delim(file.path(args[2],"triangles.tsv"),header=FALSE,
                                 colClasses="numeric",quote="",comment.char=""))
    stopifnot(identical(dim(exact),c(1001L,as.integer(m))))
    input_error <- max(abs(exact-rbind(lowerTriangle(S,diag=TRUE),t(draws))))
    stopifnot(input_error < 1e-12)
    observed <- spectrum(unpack(exact[1,]),fa)
    spectra <- apply(exact[-1,],1,function(v) spectrum(unpack(v),fa))
}
cutoffs <- rowQuantiles(spectra,probs=.95,type=7)
ev <- read("eigenvalues.tsv")
sim <- read("simulated.tsv")
stopifnot(identical(sim$draw,1:1000), identical(ev$rank,seq_len(n)))
err <- c(observed=max(abs(ev$observed-observed)), simulated=max(abs(as.matrix(sim[,-1])-t(spectra))),
         cutoff=max(abs(ev$cutoff-cutoffs)), difference=max(abs(ev$difference-observed+cutoffs)))
below <- function(v) which(observed<v)[1]-1L
last <- function(v) max(c(0L,which(observed>v)))
stopifnot(below(cutoffs)==summary$before_first_below, last(cutoffs)==summary$last_above,
          below(cutoffs)==summary$script_count)
if (fa) {
    corrections <- read("smoothing.tsv")
    stopifnot(identical(corrections$draw,0:1000))
    delta <- function(x) norm(x-as.matrix(nearPD(x,corr=TRUE)$mat),"F")
    changes <- c(delta(S),apply(draws,2,function(x)delta(unpack(x))))
    err <- c(err,smoothing=max(abs(changes-corrections$frobenius_change)))
}
# Separate check using the study's generator and an independent R random stream.
set.seed(39349817)
original <- replicate(1000,spectrum(unpack(mvrnorm(1,mu,V)),fa))
q <- rowQuantiles(original,probs=.95)
report <- c(err,input_error=input_error,
            rebuilt_max=max(abs(rebuilt-spectra)),
            rebuilt_changed=sum(apply(abs(rebuilt-spectra)>1e-6,2,any)),
            rebuilt_cutoff=max(abs(rowQuantiles(rebuilt,probs=.95)-cutoffs)),
            rebuilt_first=below(rowQuantiles(rebuilt,probs=.95)),first=below(cutoffs),last=last(cutoffs),mass_first=below(q),mass_last=last(q),
            max_cutoff_shift=max(abs(q-cutoffs)))
write.table(t(report),file=file.path(args[2],"reference.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
writeLines(c(R.version.string,sapply(c("Matrix","psych","MASS","matrixStats","gdata"),
          function(x)paste(x,as.character(packageVersion(x))))),file.path(args[2],"versions.txt"))
