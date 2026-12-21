# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check of complete families with base R.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 4)
x <- read.delim(args[1], quote="", comment.char="", check.names=FALSE, colClasses="character",
                encoding="UTF-8", na.strings=NULL)
v <- switch(args[2],
    coefficient=as.numeric(x$coefficient)/as.numeric(x$coefficient_se),
    z=as.numeric(x$coefficient_z),
    enrichment=NULL,
    "coefficient-p"=NULL,
    stop("unknown test"))
if (is.null(v)) {
    p <- as.numeric(if (args[2] == "enrichment") x$enrichment_p else x$coefficient_p)
    lp <- log(p)
} else {
    p <- pnorm(v, lower.tail=FALSE)
    lp <- pnorm(v, lower.tail=FALSE, log.p=TRUE)
}
method <- switch(args[3], bh="BH", bonferroni="bonferroni", stop("unknown method"))
stopifnot(all(is.finite(lp)))
adj <- ave(p, x$family, FUN=function(y) p.adjust(y, method))
stopifnot(all(is.finite(adj)))
options(digits=17)
write.table(data.frame(p, lp, adj), args[4], sep="\t", row.names=FALSE, quote=FALSE)
cat(R.version.string, "\n")
