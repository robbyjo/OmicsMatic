# SPDX-License-Identifier: GPL-3.0-or-later
# Independent reference on the pinned published library and author function.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
setwd(args[1])
suppressPackageStartupMessages(library(limma))
stopifnot(as.character(packageVersion("limma")) == "3.68.5",
          as.character(packageVersion("statmod")) == "1.5.2")
source("study.R", local=TRUE)
options(digits=17)
emit <- function(mat, label, file) {
    stopifnot(is.matrix(mat), all(is.finite(mat)), !is.null(rownames(mat)), !is.null(colnames(mat)))
    cat(paste(c(label,colnames(mat)),collapse="\t"),"\n",sep="",file=file)
    write.table(mat, file=file, append=TRUE, sep="\t", quote=FALSE, col.names=FALSE)
}
read_matrix <- function(file) {
    as.matrix(read.delim(file, row.names=1, check.names=FALSE, na.strings=NULL, quote="", comment.char=""))
}
check <- function(label, counts, design, keep=NULL, depth=NULL, span=NULL) {
    stopifnot(identical(rownames(design),colnames(counts)), !anyDuplicated(rownames(counts)))
    stopifnot(all(keep %in% colnames(design)))
    dir.create(label, showWarnings=FALSE)
    path <- function(name) file.path(label, paste0(name, ".tsv"))
    emit(counts, "feature", path("counts"))
    emit(design, "sample", path("design"))
    if (is.null(depth)) {
        depth <- colSums(counts)
        depth[depth == 0] <- median(depth)
    } else {
        emit(matrix(depth, ncol=1, dimnames=list(colnames(counts),"library_size")), "sample", path("libraries"))
    }
    if (is.null(span)) v <- limma::voom(counts, design=design, lib.size=depth, save.plot=TRUE)
    else v <- limma::voom(counts, design=design, lib.size=depth, adaptive.span=FALSE, span=span, save.plot=TRUE)
    dimnames(v$weights) <- dimnames(counts)
    coefs <- limma::lmFit(v$E, design=design, weights=v$weights)$coefficients
    res <- v$E - tcrossprod(coefs,design)
    # Author's unaltered per-feature weighted lm, residual and effect restoration.
    adj <- calcResiduals(v$E, design, varsToAddBackIn=keep, sampleWeights=v$weights)
    trend <- cbind(mean_log_count=v$voom.line$x, fitted_root_sd=v$voom.line$y)
    rownames(trend) <- rownames(counts)[rowSums(counts) != 0][order(v$voom.xy$x)]
    emit(trend, "feature", path("trend"))
    emit(v$E, "feature", path("logcpm"))
    emit(v$weights, "feature", path("weights"))
    emit(coefs, "feature", path("coefficients"))
    emit(res, "feature", path("residuals"))
    emit(adj, "feature", path("adjusted"))
    cat(label,nrow(counts),ncol(counts),"\n")
}

check("fixture", read_matrix("existing-counts.tsv"), read_matrix("existing-design.tsv"))
set.seed(183)
s <- paste0("sample_", 1:16)
x <- matrix(rnbinom(257L*16L, mu=rep(seq(1,60,length.out=257),16), size=4),
            257L, dimnames=list(paste0("rna_",1:257),s))
x[1,] <- 0
d <- model.matrix(~ batch + age + group, data=data.frame(row.names=s, batch=factor(rep(1:3,len=16)),
                  age=round(rnorm(16,45,15),3), group=rep(0:1,8)))
zero <- x
zero[,5] <- 0
check("median", zero, d)
check("fixed", x, d, keep="group", depth=colSums(x) * rep(c(.9,1.2),8), span=.5)

meta <- read.delim("p134-source/samples.tsv", row.names=1, check.names=FALSE)
counts <- read_matrix("p134-source/counts.tsv")
stopifnot(identical(dim(counts), c(25448L,9L)), sum(counts != floor(counts)) == 44864L)
check("pancreas", counts, model.matrix(~cell_line, meta))

# Read the exact pinned serialized slots without needing extra S4 packages.
load("airway.RData")
counts <- attr(attr(attr(airway, "assays"), "data"), "listData")[[1]]
coldata <- attr(airway, "colData")
dimnames(counts) <- list(attr(attr(attr(airway, "rowRanges"), "partitioning"), "NAMES"),
                         attr(coldata, "rownames"))
roster <- read.csv("sample_table.csv", row.names=1)
stopifnot(identical(dim(counts),c(63677L,8L)), sum(counts) == 175516423, sum(rowSums(counts)==0) == 30208,
          identical(colnames(counts),rownames(roster)), !anyDuplicated(rownames(counts)))
for (field in c("Run","cell","dex","albut"))
    stopifnot(identical(as.character(attr(coldata,"listData")[[field]]), roster[[field]]))
roster$dex <- factor(roster$dex, levels=c("untrt","trt"))
check("airway", counts, model.matrix(~cell+dex, roster), keep="dextrt")
cat(R.version.string, "\n")
