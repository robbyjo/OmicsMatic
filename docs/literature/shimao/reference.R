# SPDX-License-Identifier: GPL-3.0-or-later
# Independently check the published tree in R. No tree-search code is shared with Java.
args <- commandArgs(trailingOnly=TRUE)
if (!requireNamespace("phangorn", quietly=TRUE) || !requireNamespace("ape", quietly=TRUE)) {
    message("SKIP3. Supply phangorn and ape if permitted or skip this comparison.")
    quit(status=3)
}
stopifnot(length(args)==3L, !file.exists(args[3L]))
suppressPackageStartupMessages(library(phangorn))
t <- ape::read.tree(args[1L])
calls <- read.delim(args[2L], check.names=FALSE, colClasses="character", quote="", comment.char="")
stopifnot(!anyDuplicated(t$tip.label), !anyDuplicated(calls$accession),
          setequal(t$tip.label, calls$accession), ape::is.binary(t), !ape::is.rooted(t))
m <- as.matrix(calls[,-1])
rownames(m) <- calls$accession
y <- phyDat(m, type="USER", levels=as.character(0:4), ambiguity=".")
site <- parsimony(t,y,site="site")[attr(y,"index")]
score <- parsimony(t,y)
stopifnot(length(site)==ncol(m), sum(site)==score)
neighbors <- nni(t)
stopifnot(length(neighbors)==2L*(nrow(m)-3L))
values <- vapply(neighbors, function(tree) parsimony(tree,y), numeric(1))
stopifnot(min(values)>=score)
writeLines(c(as.character(packageVersion("phangorn")),as.character(packageVersion("ape")),
             paste(site, collapse=" "), paste(values, collapse=" ")), args[3L])
