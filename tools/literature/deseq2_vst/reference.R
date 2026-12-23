# Public EPICC control. The notebook's transformation uses the fitted patient design.
# No notebook code is sourced or evaluated. The raw count and annotation order is retained.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L || (length(args)==3L && identical(args[3], "trend-only")))
trendOnly <- length(args)==3L
suppressPackageStartupMessages(library(DESeq2))
stopifnot(as.character(getRversion()) == "4.6.1", as.character(packageVersion("DESeq2")) == "1.52.0")
options(digits=17, warn=1)
sourceDir <- normalizePath(args[1])
out <- args[2]
stopifnot(dir.create(out))
setwd(out)
input <- function(name) file.path(sourceDir, name)
selected <- scan(input("ListRNAPass.EPICC.txt"), "", quiet=TRUE)
anno <- read.table(gzfile(input("compiledGeneInfo.txt.gz")), header=TRUE, comment.char="", quote="")
ribosomal <- scan(input("ribosomal_genes_hsa03010.txt"), "", quiet=TRUE)
keep <- with(anno, GeneID[Type=="protein_coding" & Chr %in% paste0("chr",c(1:22,"X","Y")) &
                            !Name %in% ribosomal])
f <- input("All_EPICC_counts.allgenes.txt.gz")
header <- names(read.delim(gzfile(f), nrows=0, check.names=FALSE))
types <- ifelse(header=="GeneID", "character", ifelse(header %in% selected, "integer", "NULL"))
counts0 <- read.delim(gzfile(f), check.names=FALSE, colClasses=types, comment.char="", quote="")
stopifnot(nrow(counts0)==58243L, length(selected)==297L, !anyDuplicated(selected),
          all(selected %in% names(counts0)), !anyDuplicated(counts0$GeneID))
sel <- counts0$GeneID %in% keep
counts1 <- as.matrix(counts0[sel, selected, drop=FALSE])
rownames(counts1) <- counts0$GeneID[sel]
rm(counts0)
patient <- sub("(C\\d+)\\S+", "\\1", selected)
region <- sub("C\\d+_(\\S)\\d+_\\S+", "\\1", selected)
patient[region=="E"] <- "Normal"
info <- data.frame(Patient=factor(patient),row.names=selected)
writeTsv <- function(df, file) write.table(df,file,quote=FALSE,sep="\t",row.names=FALSE)
writeTsv(data.frame(gene=rownames(counts1),counts1,check.names=FALSE),"counts.tsv")
writeTsv(data.frame(sample=selected,group=patient),"groups.tsv")
message("Prepared ", nrow(counts1), " rows, ", ncol(counts1), " samples, ", nlevels(info$Patient), " groups")
dds <- DESeqDataSetFromMatrix(counts1, info, design=~Patient)
if (trendOnly) {
    dds <- estimateSizeFactors(dds)
    dds <- estimateDispersionsGeneEst(dds)
    dds <- estimateDispersionsFit(dds, fitType="parametric")
} else {
    dds <- DESeq(dds, modelMatrixType="expanded", betaPrior=TRUE)
}
transformed <- assay(varianceStabilizingTransformation(dds,blind=FALSE))
stopifnot(identical(dimnames(transformed), dimnames(counts1)), all(is.finite(transformed)))
fitted <- dispersionFunction(dds)
type <- attr(fitted,"fitType")
if (type=="parametric") {
    values <- attr(fitted,"coefficients")[c("asymptDisp","extraPois")]
} else if (type=="mean") {
    values <- c(mean=attr(fitted,"mean"))
} else if (type=="local") {
    upper <- max(counts(dds,normalized=TRUE))
    values <- c(max_normalized=upper,setNames(fitted(sinh(seq(0,asinh(upper),length.out=1000))[-1]),paste0("d",1:999)))
} else stop("Unsupported trend")
writeTsv(data.frame(fit=type,parameter=names(values),value=sprintf("%.17g",values)), "trend.tsv")
writeTsv(data.frame(sample=selected,size_factor=sprintf("%.17g",sizeFactors(dds))), "factors.tsv")
writeTsv(data.frame(gene=rownames(counts1),transformed,check.names=FALSE),"expected.tsv")
writeTsv(data.frame(genes=nrow(counts1),samples=ncol(counts1),groups=nlevels(info$Patient),
                    normal=sum(patient=="Normal"),zeros=sum(rowSums(counts1)==0),
                    total=sum(counts1),fit=type,
                    reference=if (trendOnly) "trend-only" else "expanded",
                    replaced=if (trendOnly) NA_integer_ else sum(mcols(dds)$replace,na.rm=TRUE)),
         "dimensions.tsv")
message("Completed EPICC VST using ", type)
