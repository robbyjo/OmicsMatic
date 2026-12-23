# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla. All input/output paths are relative to a fresh test directory.
options(digits=17)
if (file.exists("st4.tsv")) {
    x <- read.delim("st4.tsv", check.names=FALSE)
    # Conservative intervals for PLINK 1.9 output rounded to four significant digits.
    half <- function(z) 0.5000001 * 10^(floor(log10(abs(z)))-3)
    a <- abs(x$stat)
    df <- x$n-13
    lo <- 2*pt(-(a+half(a)), df)
    hi <- 2*pt(-pmax(0,a-half(a)), df)
    agree <- x$p+half(x$p) >= lo & x$p-half(x$p) <= hi
    stopifnot(all(is.finite(x$p)), all(df>0), all(is.finite(a)))
    write.table(data.frame(term=x$term,agree=as.integer(agree)), "intervals.tsv",
                quote=FALSE, row.names=FALSE, sep="\t")
}

a <- read.delim("multi.tsv",check.names=FALSE,na.strings="NA")
b <- read.delim("single.tsv",check.names=FALSE,na.strings="NA")
design <- c("age","sex",paste0("pc",1:10))
prepare <- function(x, traits, offset, filename) {
    z <- x[c("fid","iid")]
    for (name in traits) {
        good <- complete.cases(x[,c(design,name)])
        fit <- lm.fit(cbind(1,as.matrix(x[good,design])),log(x[good,name]))
        r <- rank(fit$residuals,ties.method="average")
        score <- rep(NA_real_,nrow(x))
        score[good] <- qnorm((r-offset)/(length(r)+1-2*offset))
        z[[name]] <- score
    }
    write.table(z, filename, quote=FALSE, row.names=FALSE, sep="\t")
}
prepare(a, c("levelA","levelB"), 0.5, "midpoint.tsv")
prepare(b, "levelA", 0.375, "blom.tsv")
