# SPDX-License-Identifier: GPL-3.0-or-later
a <- commandArgs(trailingOnly=TRUE)
x <- as.matrix(read.delim(gzfile(a[1]), row.names=1, check.names=FALSE))
features <- read.delim(a[2])$gene
for (k in c('include','exclude')) {
    z <- if (k == "include") x else x[!startsWith(rownames(x),"ERCC-"),]
    lib <- colSums(z)
    ok <- lib >= 50000 & lib <= 750000 & colSums(z>0) >= 300 &
        colSums(z[startsWith(rownames(z),"MT-"),]) / lib * 100 <= 10
    y <- log1p(sweep(z[features,ok], 2, lib[ok], "/") * 10000)
    s <- scale(t(y))
    s[s>10] <- 10
    write.table(data.frame(cell=rownames(s),s, check.names=FALSE),file=paste0(a[3],k,'.tsv'),
                row.names=FALSE, quote=FALSE, sep="\t")
}
