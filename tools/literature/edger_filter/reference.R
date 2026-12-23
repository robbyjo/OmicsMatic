# Reference comparisons for the matrix operations only. No package installation.
suppressPackageStartupMessages(library(edgeR))
stopifnot(as.character(packageVersion("edgeR")) == "4.10.7")
options(digits=17)
argv <- commandArgs(trailingOnly=TRUE)
stopifnot(length(argv) == 1)
setwd(argv[1])
read <- function(name) read.delim(name, check.names=FALSE, row.names=1, quote="",
                                  stringsAsFactors=FALSE, na.strings=character())
saveTable <- function(data, name) write.table(data, name, sep="\t", row.names=FALSE, quote=FALSE)
for (folder in list.dirs(".", full.names=FALSE, recursive=FALSE)) {
    if (!file.exists(file.path(folder, "rule.txt"))) next
    setwd(folder)
    rule <- readLines("rule.txt")
    y <- as.matrix(read("counts.tsv"))
    libs <- colSums(y)
    args <- list(y=y)
    if (file.exists("groups.tsv")) args$group <- read("groups.tsv")$group
    if (file.exists("design.tsv")) args$design <- as.matrix(read("design.tsv"))
    if (file.exists("libraries.tsv")) {
        libs <- read("libraries.tsv")$library_size
        args$lib.size <- libs
    }
    if (folder == "custom") {
        args$min.count <- 4
        args$min.total.count <- 18
        args$large.n <- 3
        args$min.prop <- 0.4
    }
    n <- ncol(y)
    keep <- switch(rule,
        filterByExpr=do.call(edgeR::filterByExpr, args),
        p104=rowSums(y >= 5) >= ceiling(2*n/5),
        p182=rowSums(y >= 10) >= 158,
        p183=rowSums(y > 6 & as.matrix(read("tpm.tsv")) > .1) >= ceiling(n/5),
        p212=rowSums(y < 5) < n/4,
        p237=rowSums(edgeR::cpm(y, lib.size=libs) >= 2) >= ceiling(n/4),
        sum=rep(TRUE, nrow(y)), stop("Unsupported rule"))
    saveTable(data.frame(feature_id=rownames(y), keep=keep, total=rowSums(y)), "expected.tsv")
    if (folder %in% c("pilot","expanded")) {
        # Explicit post-filter library recalculation for this comparison.
        model <- edgeR::calcNormFactors(edgeR::DGEList(counts=y[keep,,drop=FALSE]),method="TMM")
        normalized <- edgeR::cpm(model,log=TRUE,prior.count=2)
        saveTable(data.frame(sample_id=colnames(model), library_size=model$samples$lib.size,
                             norm_factor=model$samples$norm.factors), "factors.tsv")
        saveTable(data.frame(feature_id=rownames(normalized),normalized,check.names=FALSE),"log.tsv")
    }
    if (!is.null(args$design))
        saveTable(data.frame(sample_id=colnames(y), leverage=hat(args$design)), "hat.tsv")
    if (file.exists("replicates.tsv")) {
        ids <- read("replicates.tsv")$replicate_id
        subset <- edgeR::sumTechReps(y[keep,,drop=FALSE],ID=ids)
        saveTable(data.frame(feature_id=rownames(subset), subset, check.names=FALSE), "merged.tsv")
    }
    setwd("..")
}
