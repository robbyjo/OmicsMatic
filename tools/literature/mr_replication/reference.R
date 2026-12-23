# SPDX-License-Identifier: GPL-3.0-or-later
# Called only by verify.py after checking the upstream source digest.
args <- commandArgs(trailingOnly=TRUE)
source(args[1], local=TRUE)
x <- read.delim(args[2], check.names=FALSE)
sets <- split(seq_len(nrow(x)), x$group)
models <- vapply(sets, function(i) {
    fn <- if (length(i) == 1L) mr_wald_ratio else mr_ivw
    r <- fn(x$bx[i], x$by[i], x$sx[i], x$sy[i], list())
    c(n=r$nsnp, b=r$b, se=r$se, p=r$pval, family=x$family[i[1L]])
}, numeric(5L))
out <- data.frame(group=as.integer(colnames(models)), t(models))
out$q <- ave(out$p, out$family, FUN=function(v) p.adjust(v, "BH"))
stopifnot(all(is.finite(as.matrix(out))), nrow(out)==34388L, sum(out$q<.05)==474L)
options(digits=17)
write.table(out, args[3], sep="\t", quote=FALSE, row.names=FALSE)
cat(R.version.string, "\n")
