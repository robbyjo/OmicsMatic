# Rebuild the two tagged ashr experiments and a measured Pasilla RNA-seq contrast.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
refs <- normalizePath(args[1], mustWork = TRUE)
out <- args[2]
stopifnot(dir.create(out, recursive = TRUE))
library(ashr)
options(digits = 17)
save_input <- function(id, x, s, file) {
    # Ensure that the text round trip preserves the exact original binary doubles.
    strnum <- function(v) ifelse(is.na(v), "NA", sprintf("%.17g", v))
    tab <- data.frame(id = id, betahat = strnum(x), sebetahat = strnum(s))
    write.table(tab, file.path(out, paste0(file, ".tsv")), sep = "\t", quote = FALSE, row.names = FALSE)
}
code <- readLines(file.path(refs, "adaptive_shrinkage.Rmd"))
chunk <- function(label) {
    start <- grep(paste0("^```\\{r ", label, "(,|\\})"), code)
    stopifnot(length(start) == 1L)
    end <- start + which(code[(start+1):length(code)] == "```")[1]
    parse(text = code[(start+1):(end-1)])
}
eval(chunk("initialize"))
eval(chunk("run_ash"))
save_input(seq_len(NSAMP), sim.spiky$input$betahat, s, "vignette-spiky")
save_input(seq_len(NSAMP), sim.bignormal$input$betahat, s, "vignette-bignormal")
saveRDS(list(spiky = beta.spiky.ash, bignormal = beta.bignormal.ash), file.path(out,"vignette-fit.rds"))

# The authors' cell-culture count table, seven fly libraries, design ~ condition.
suppressPackageStartupMessages(library(DESeq2))
cnt <- as.matrix(read.delim(file.path(refs, "pasilla_gene_counts.tsv"), row.names = "gene_id"))
meta <- read.csv(file.path(refs, "pasilla_sample_annotation.csv"), row.names = 1)
rownames(meta) <- sub("fb$", "", rownames(meta))
meta <- meta[colnames(cnt), c("condition", "type")]
stopifnot(identical(rownames(meta), colnames(cnt)))
meta$condition <- relevel(factor(meta$condition), "untreated")
dds <- DESeqDataSetFromMatrix(cnt, meta, ~ condition)
# Keep every measured gene, including the original all-zero and missing-MLE cases.
dds <- DESeq(dds, quiet = TRUE)
coef <- "condition_treated_vs_untreated"
res <- results(dds, name = coef, independentFiltering = FALSE)
save_input(rownames(res), res$log2FoldChange, res$lfcSE, "pasilla")
finite <- is.finite(res$log2FoldChange) & is.finite(res$lfcSE) & res$lfcSE > 0
save_input(rownames(res)[finite], res$log2FoldChange[finite], res$lfcSE[finite], "pasilla-finite")
shrunk <- lfcShrink(dds, coef = coef, res = res, type = "ashr", quiet = TRUE)
saveRDS(list(id = rownames(shrunk), PosteriorMean = shrunk$log2FoldChange, PosteriorSD = shrunk$lfcSE),
        file.path(out,"pasilla-deseq2-comparator.rds"))
writeLines(c(paste("ashr",packageVersion("ashr")),paste("DESeq2",packageVersion("DESeq2")),
             paste("vignette_rows",NSAMP),paste("pasilla_genes",nrow(cnt)),paste("pasilla_finite",sum(finite)),
             paste("pasilla_libraries",ncol(cnt))), file.path(out,"input-summary.txt"))
