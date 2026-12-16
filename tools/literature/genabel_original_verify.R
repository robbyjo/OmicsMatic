# SPDX-License-Identifier: GPL-3.0-or-later
a <- commandArgs(TRUE)
d <- a[1]
x <- readRDS(a[2]);y <- readRDS(file.path(d,"polygenic.rds"))
stopifnot(identical(class(x),class(y)),identical(names(x),names(y)))
for (k in setdiff(names(x),"call")) stopifnot(identical(x[[k]],y[[k]]))
stopifnot(is.call(x$call),is.call(y$call))
tab <- function(n) read.delim(file.path(d,n),colClasses="character",check.names=FALSE,quote="",na.strings=character())
check <- function(text,ref) {
    # Distinguish source NaN, ordinary missing values and infinities in addition to finite values.
    val <- as.numeric(text)
    stopifnot(identical(is.na(val),unname(is.na(ref))),identical(is.nan(val),unname(is.nan(ref))),
              identical(val[!is.na(val)],unname(ref[!is.na(ref)])))
}
rr <- tab("residuals.tsv");stopifnot(identical(rr$id,names(x$residualY)),identical(rr$measured=="TRUE",as.vector(x$measuredIDs)))
for(k in c("residualY","pgresidualY","grresidualY")) check(rr[[k]],x[[k]])
ff <- tab("fit.tsv");t <- tail(x$h2an$estimate,1);h <- x$esth2
check(as.character(unlist(ff[1,])),as.numeric(c(sum(x$measuredIDs),h,t,h*t,(1-h)*t,x$h2an$minimum)))
bb <- tab("fixed-effects.tsv");check(bb$estimate,as.numeric(head(x$h2an$estimate,nrow(bb))))
iv<-tab("inverse.tsv");stopifnot(identical(iv$id,rownames(x$InvSigma)),identical(names(iv)[-1],colnames(x$InvSigma)))
for(i in seq_len(ncol(x$InvSigma))) check(iv[[i+1]],x$InvSigma[,i])
cat(nrow(rr),sum(x$measuredIDs),length(x$InvSigma),length(setdiff(names(x),"call")),nrow(bb),
    sum(is.nan(x$grresidualY)),sum(is.na(x$residualY)),x$h2an$code,sep="\t")
