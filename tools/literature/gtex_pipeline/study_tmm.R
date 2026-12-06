# Independent edgeR CPM/TMM and base R rank-normalization on the public P157 cohort.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% c(2L,3L), !dir.exists(args[[2]]))
dir.create(args[[2]], recursive=TRUE)
suppressPackageStartupMessages(library(edgeR))
suppressPackageStartupMessages(library(data.table))
read_gct <- function(metric) {
  path <- file.path(args[[1]], paste0(metric, ".gct.gz"))
  tab <- fread(cmd=paste("gzip -dc", shQuote(path)), skip=2, check.names=FALSE)
  d <- as.matrix(tab[, -c(1,2)])
  rownames(d) <- tab[[1]]
  d
}
counts <- read_gct("count")
tpm <- read_gct("tpm")
stopifnot(identical(dimnames(counts), dimnames(tpm)))
keep <- rowSums(tpm >= 0.1) >= 0.2 * ncol(tpm) & rowSums(counts >= 6) >= 0.2 * ncol(counts)
samples <- colnames(counts)
rm(tpm)
gc()
object <- calcNormFactors(DGEList(counts=counts), method="TMM")
if (length(args) == 3L) {
  factors <- read.delim(args[[3]], row.names=1L, check.names=FALSE)
  stopifnot(identical(rownames(factors), colnames(counts)), all(is.finite(factors$factor)),
            all(factors$factor > 0))
  object$samples$norm.factors <- factors$factor
}
cp <- cpm(object, normalized.lib.sizes=TRUE, log=FALSE)[keep,,drop=FALSE]
norm <- t(apply(cp, 1, function(x) qnorm(rank(x, ties.method="average")/(length(x)+1))))
dst <- args[[2]]
writeLines(rownames(norm), file.path(dst,"genes.txt"))
writeLines(samples, file.path(dst,"samples.txt"))
writeBin(as.double(t(norm)), file.path(dst,"values.f64"), endian="little", size=8)
write.table(object$samples, file.path(dst,"library-factors.tsv"), sep="\t", quote=FALSE)
writeLines(c(R.version.string, paste("edgeR", packageVersion("edgeR")),
             paste("data.table", packageVersion("data.table"))), file.path(dst,"runtime.txt"))
