# Reference preprocessing and score calculation for P032 Extended Data Fig. 10a.
# See Zenodo 13924126, Main_figure_scripts/Extended_Fig6a_MED12_CAR-T_activation_score.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) stop("Use COUNTS_GZ PREPARED_SOURCE_DIR NEW_OUTPUT_DIR MODE")
counts_file <- args[[1L]]
source_dir <- args[[2L]]
out <- args[[3L]]
if (dir.exists(out) || !dir.create(out)) stop("Choose a new output directory")
mode <- match.arg(args[[4L]], c("historical", "preprocessing-sensitivity"))
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(SummarizedExperiment))
pkg <- function(x) as.character(packageVersion(x))
if (mode == "historical") {
  stopifnot(pkg("DESeq2") == "1.32.0", pkg("SummarizedExperiment") == "1.22.0",
            pkg("GSVA") == "1.40.1")
}

counts <- as.matrix(read.delim(gzfile(counts_file), row.names = 1, check.names = FALSE))
storage.mode(counts) <- "integer"
meta <- read.csv(file.path(source_dir, "original-metadata.csv"), check.names = FALSE, stringsAsFactors = FALSE)
meta <- meta[meta$Sample_geo_accession %in% colnames(counts) & meta$Type == "CAR", , drop = FALSE]
observed <- read.delim(file.path(source_dir, "published-scores.tsv"), check.names = FALSE)
stopifnot(nrow(counts) == 39376L, nrow(meta) == 12L, !anyDuplicated(meta$Sample_geo_accession),
          identical(meta$Sample_geo_accession, observed$sample_id))
rownames(meta) <- meta$Sample_geo_accession
counts <- counts[, rownames(meta), drop = FALSE]
meta$Donor <- factor(meta$Donor)
meta$Treatment <- factor(meta$Treatment)
meta$Genotype <- factor(meta$Genotype)
reference <- meta$Genotype == "AAVS1"
fit <- DESeqDataSetFromMatrix(counts[, reference, drop = FALSE], meta[reference, , drop = FALSE], ~Donor + Treatment)
fit <- DESeq(fit)
effect <- results(fit, contrast = c("Treatment", "stimulated", "unstimulated"))
keep <- !is.na(effect$padj) & effect$padj < 0.01 & effect$log2FoldChange > 2 & effect$baseMean > 10
genes <- rownames(effect)[keep]
if (!length(genes)) stop("The recovered gene set is empty")
writeLines(paste(c("up_car", "P032 published gene-set rule", genes), collapse = "\t"),
           file.path(out, "signature.gmt"))

score_input <- counts[rowSums(counts) >= 10, , drop = FALSE]
vst_data <- vst(DESeqDataSetFromMatrix(score_input, meta, ~Genotype))
expr <- assay(vst_data)
stopifnot(all(is.finite(expr)), identical(colnames(expr), observed$sample_id))
f <- file(file.path(out, "expression.tsv"), open = "wt")
writeLines(paste(c("sample_id", rownames(expr)), collapse = "\t"), f)
for (i in seq_len(ncol(expr))) {
  writeLines(paste(c(colnames(expr)[i], sprintf("%.17g", expr[, i])), collapse = "\t"), f)
}
close(f)
stats <- c(mode = mode, DESeq2 = pkg("DESeq2"), SummarizedExperiment = pkg("SummarizedExperiment"),
           R = paste(R.version$major, R.version$minor, sep = "."),
           samples = ncol(expr), expressed_genes = nrow(expr), signature_members = length(genes),
           signature_in_matrix = sum(genes %in% rownames(expr)), source_reported_signature_members = 797)
write.table(data.frame(name = names(stats), value = unname(stats)), file.path(out, "preprocessing.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
if (mode == "historical") {
  se <- SummarizedExperiment(assays = list(counts = expr))
  colData(se) <- S4Vectors::DataFrame(meta)
  scores <- assay(GSVA::gsva(se, list(up_car = genes), min.sz = 10, max.sz = 6000, kcdf = "Poisson"))
  stopifnot(identical(rownames(scores), "up_car"), identical(colnames(scores), observed$sample_id))
  output <- data.frame(sample_id = colnames(scores), up_car = sprintf("%.17g", scores[1L, ]))
  write.table(output, file.path(out, "original-gsva.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
