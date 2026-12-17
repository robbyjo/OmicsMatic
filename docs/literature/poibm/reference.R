# Source the exact upstream wrapper and load its compiled C backend.
args <- commandArgs(trailingOnly=TRUE)
dyn.load(args[1])
source(args[2])
counts <- read.delim("counts.tsv", check.names=FALSE)
samples <- read.delim("batches.tsv", check.names=FALSE)
a <- as.matrix(counts[, -(1:2), drop=FALSE])
rownames(a) <- counts$gene
batch <- samples$batch[match(colnames(a), samples$sample)]
keep <- rep(TRUE, ncol(a))
if (args[3] == "r006") {
    keep <- colSums(a) >= 1e7 & colSums(a[counts$protein_coding==1,,drop=FALSE])/colSums(a) >= .6
}
x <- a[, keep & batch=="target", drop=FALSE]
y <- a[, keep & batch=="source", drop=FALSE]
passed <- rep(TRUE, nrow(a))
if (args[3] == "r006") {
    cpm <- function(mat) rowMeans(sweep(mat, 2, colSums(mat)/1e6, "/"))
    passed <- cpm(x) >= .5 | cpm(y) >= .5
}
x <- x[passed,,drop=FALSE]
y <- y[passed,,drop=FALSE]
storage.mode(x) <- storage.mode(y) <- "double"
set.seed(51)
fit <- poibm.fit(x, y, rho=1.0, max.iter=100L, max.resets=20L)
adjusted <- poibm.apply(y, fit)
stopifnot(all(is.finite(adjusted)), all(is.finite(fit$c)))
options(digits=17, scipen=999)
save.table <- function(tab, name)
    write.table(tab, paste0("ref-",name,".tsv"), sep="\t", row.names=FALSE, quote=FALSE)
save.table(data.frame(gene=rownames(y),coefficient=fit$c), "factors")
save.table(data.frame(gene=rownames(y),adjusted,check.names=FALSE), "adjusted")
save.table(data.frame(gene=rownames(y),round(adjusted),check.names=FALSE), "rounded")
save.table(data.frame(sample=colnames(a),status=ifelse(keep,"retained","excluded")), "qc")
save.table(data.frame(gene=rownames(a)[!passed]), "excluded")
