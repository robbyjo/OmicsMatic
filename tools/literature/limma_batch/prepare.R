# P046 public RSEM gene-level control for limma batch adjustment.
# Usage: Rscript --vanilla prepare.R DATASET OUTPUT.tsv
# DATASET/rna/{accession}.tsv holds the 14 released gene-level files.
# The independently assembled count table is DATASET/../ds/counts.tsv.
# This is a blind reference transformation. No author sample or batch model is inferred.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 2L)
dataset <- normalizePath(args[[1L]], mustWork=TRUE)
target <- args[[2L]]
if (file.exists(target)) stop("Choose a new output file")
if (!dir.exists(dirname(target))) stop("Create the output directory first")
options(warn=1)
suppressPackageStartupMessages({
    library(tximport)
    library(DESeq2)
})
stopifnot(as.character(getRversion()) == "4.6.1",
          as.character(packageVersion("tximport")) == "1.40.0",
          as.character(packageVersion("DESeq2")) == "1.52.0")
tab <- function(path) read.delim(path, header=TRUE, check.names=FALSE, quote="",
                                 comment.char="", na.strings=character(), colClasses=c("character", rep("numeric",14L)))
reference <- tab(file.path(dirname(dataset),"ds","counts.tsv"))
features <- reference[[1L]]
samples <- names(reference)[-1L]
stopifnot(names(reference)[1L] == "gene", length(features) == 59526L, length(samples) == 14L,
          all(nzchar(features)), !anyDuplicated(features), all(grepl("^4DNFI[A-Z0-9]+$",samples)),
          !anyDuplicated(samples), !any(grepl("[\t\r\n]",features)))
files <- setNames(file.path(dataset,"rna",paste0(samples,".tsv")),samples)
stopifnot(all(file.exists(files)))
readRsem <- function(path) {
    m <- read.delim(path, header=TRUE, check.names=FALSE, quote="", comment.char="",
                    na.strings=character(), colClasses=c(gene_id="character"))
    stopifnot(identical(m$gene_id,features))
    m
}
tx <- tximport::tximport(files, type="rsem", txIn=FALSE, txOut=FALSE,
                         countsFromAbundance="no", importer=readRsem)
stopifnot(identical(rownames(tx$counts),features), identical(colnames(tx$counts),samples),
          all(is.finite(tx$counts)), all(tx$counts >= 0), all(tx$counts == as.matrix(reference[-1L])),
          all(is.finite(tx$length)), all(tx$length >= 0))
cat("Input features",length(features),"samples",length(samples),"checked counts",length(tx$counts),
    "fractional counts",sum(tx$counts != round(tx$counts)),"zero effective lengths",sum(tx$length==0),
    "positive counts at zero effective length",sum(tx$length==0 & tx$counts>0),"\n")
# Gene-level RSEM files have zero effective lengths even at positive counts.
# Do not fabricate offsets, omit genes or claim a length-corrected transformation.
warning("Using rounded gene counts without transcript-length offsets. DESeqDataSetFromTximport requires positive lengths.", call.=FALSE)
dds <- DESeq2::DESeqDataSetFromMatrix(countData=round(tx$counts),
                                      colData=data.frame(row.names=samples), design=~1)
stopifnot(all(DESeq2::counts(dds) == round(tx$counts)))
cat("All-zero rows after DESeq2 rounding",sum(rowSums(DESeq2::counts(dds)) == 0),"\n")
transformed <- DESeq2::rlog(dds, blind=TRUE)
z <- SummarizedExperiment::assay(transformed)
stopifnot(identical(dimnames(z),dimnames(tx$counts)), all(is.finite(z)))
cat("Finite transformed entries",length(z),"range",sprintf("%.17g",range(z)),"\n")
lines <- do.call(paste,c(list(features),lapply(seq_along(samples),function(j) sprintf("%.17g",z[,j])),sep="\t"))
writeLines(c(paste(c("feature_id",samples),collapse="\t"),lines), target, useBytes=TRUE)
check <- tab(target)
stopifnot(identical(names(check),c("feature_id",samples)), identical(check[[1]],features),
          all(abs(as.matrix(check[-1L])-z) <= 2*.Machine$double.eps*pmax(1,abs(z))))
cat("Checked written IDs, row order, sample order and numeric readback within two machine epsilons\n")
print(sessionInfo())
