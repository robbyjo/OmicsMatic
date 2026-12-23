# SPDX-License-Identifier: GPL-3.0-or-later
# Compute independent controls using unmodified R statistical functions.
args <- commandArgs(trailingOnly=TRUE)
d <- read.delim(args[1], colClasses="character", check.names=FALSE, quote="")
parseNull <- function(s) {
  a <- as.numeric(strsplit(s, "/", fixed=TRUE)[[1]])
  if (length(a) == 2) a[1] / a[2] else a[1]
}
p0 <- vapply(d$probability,parseNull,numeric(1),USE.NAMES=FALSE)
p <- vapply(seq_len(nrow(d)), function(i) {
  if (d$successes[i] == "<5") return(as.numeric(d$reported_p[i]))
  x <- as.integer(d$successes[i])
  n <- as.integer(d$trials[i])
  if (d$rule[i]=="p144" && x < 2*(n*p0[i])) return(1)
  if (d$alternative[i]=="strict.greater") return(pbinom(x,n,p0[i],lower.tail=FALSE))
  binom.test(x,n,p0[i],alternative=d$alternative[i])$p.value
},numeric(1))
q <- numeric(length(p))
for (idx in split(seq_along(p), d$family)) {
  n <- unique(as.integer(d$tests[idx]))
  stopifnot(length(n)==1, n>=length(idx))
  q[idx] <- p.adjust(p[idx],method="BH",n=n)
}
stopifnot(all(is.finite(p)), all(is.finite(q)))
options(digits=17)
write.table(data.frame(family=d$family,id=d$id,p=p,q=q),args[2],quote=FALSE,sep="\t",row.names=FALSE)
cat(R.version.string, "\n")
