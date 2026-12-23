# SPDX-License-Identifier: GPL-3.0-or-later
# Independent reference calculation on small, post-QC comparison tables.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
options(digits=17)
x <- read.delim(args[1], colClasses="character", quote="", check.names=FALSE,
                na.strings=NULL, comment.char="")
out <- args[2]
x$EFFECT <- as.numeric(x$EFFECT)
x$STDERR <- as.numeric(x$STDERR)
minus <- x$STRAND=="-"
for (key in c("ALLELE1","ALLELE2")) {
    x[[key]] <- toupper(x[[key]])
    x[[key]][minus] <- chartr("ACGT","TGCA",x[[key]][minus])
}
ref <- match(x$MARKER,x$MARKER)
flip <- x$ALLELE1!=x$ALLELE1[ref]
stopifnot(all(ifelse(flip,x$ALLELE2==x$ALLELE1[ref],x$ALLELE2==x$ALLELE2[ref])))
x$EFFECT[flip] <- -x$EFFECT[flip]
if ("STRATUM" %in% names(x)) {
    pair <- merge(subset(x, STRATUM==args[3]), subset(x, STRATUM==args[4]),
                  by=c("MARKER","COHORT"), suffixes=c(".a",".b"))
    d <- with(pair, data.frame(MARKER, COHORT, delta=EFFECT.a-EFFECT.b,
                              se=sqrt(STDERR.a^2+STDERR.b^2)))
} else {
    d <- with(x, data.frame(MARKER, COHORT, delta=EFFECT, se=STDERR))
}
stopifnot(!anyDuplicated(d[c("MARKER","COHORT")]), all(d$se>0))
write.table(d, file.path(out,"eligible.tsv"), sep="\t", row.names=FALSE, quote=FALSE)
pooled <- do.call(rbind, lapply(split(d, d$MARKER), function(q) {
    w <- q$se^-2
    b <- weighted.mean(q$delta,w)
    s <- sqrt(1/sum(w))
    z <- b/s
    Q <- sum(w*(q$delta-b)^2)
    df <- nrow(q)-1L
    data.frame(MarkerName=q$MARKER[1],Effect=b,StdErr=s,Zscore=z,
               log10P=(log(2)+pnorm(-abs(z),log.p=TRUE))/log(10),
               HetISq=if(df>0 && Q>df) 100*(1-df/Q) else 0,
               HetChiSq=Q,HetDf=df,
               log10HetP=if(df>0) pchisq(Q,df,lower.tail=FALSE,log.p=TRUE)/log(10) else 0)
}))
write.table(pooled,file.path(out,"pooled.tsv"),sep="\t",row.names=FALSE,quote=FALSE)
