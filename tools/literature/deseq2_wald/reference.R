#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run from the repository root with Rscript --vanilla .../reference.R NEW_DIR.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || file.exists(args[1L])) stop("Supply one new output directory")
out <- args[1L]
if (!requireNamespace("DESeq2", quietly = FALSE) || packageVersion("DESeq2") != "1.52.0") {
    message("SKIP3. Install DESeq2 1.52.0 and its dependencies in the R library path.")
    quit(status = 3L)
}
suppressPackageStartupMessages(library(DESeq2))
# The paired example uses UTF-8 gene and sample names.
if (!l10n_info()[["UTF-8"]] && .Platform$OS.type == "windows")
    invisible(Sys.setlocale("LC_CTYPE", ".UTF-8"))
if (!l10n_info()[["UTF-8"]]) stop("Run the reference in a UTF-8 locale")
options(warn = 1, digits = 17)
stopifnot(dir.create(out, recursive = TRUE))

write_tab <- function(x, name) {
    write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE,
                na = "NA", fileEncoding = "UTF-8")
}

write_results <- function(res, name, df = NULL) {
    tab <- as.data.frame(res)[, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")]
    if (!is.null(df)) tab$tDegreesFreedom <- df
    # Use round-trip precision and distinguish R's missing value from NaN.
    for (key in names(tab)) {
        x <- tab[[key]]
        tab[[key]] <- ifelse(is.nan(x), "NaN", ifelse(is.na(x), "NA", sprintf("%.17g", x)))
    }
    write_tab(data.frame(gene = rownames(res), tab, check.names = FALSE), name)
}

paired_example <- function() {
    read_example <- function(file) {
        read.delim(file.path("examples", "deseq2-inference", file), row.names = 1L,
                   check.names = FALSE, quote = "", fileEncoding = "UTF-8")
    }
    y <- as.matrix(read_example("counts.tsv"))
    info <- read_example("samples.tsv")
    stopifnot(identical(colnames(y), rownames(info)))
    # The paired example stores control first, then treatment, in donor order.
    info$donor <- factor(info$donor, levels = unique(info$donor))
    info$condition <- factor(info$condition, levels = unique(info$condition))
    DESeqDataSetFromMatrix(y, info, ~ donor + condition)
}

unpaired_example <- function() {
    # Include a strong outlier in a replicated group, all-zero and low-count genes,
    # plus effects in both directions to exercise adaptive independent filtering.
    set.seed(20261224)
    n <- 600L
    condition <- factor(rep(c("A", "B"), each = 6L))
    mu <- 2^runif(n, -3, 9)
    effect <- rep(c(0, 0, 0, 0, 2.5, -2.5), length.out = n)
    means <- outer(mu, rep(1, length(condition))) * 2^outer(effect, as.integer(condition) - 1L)
    y <- matrix(rnbinom(length(means), mu = as.vector(means), size = 10), nrow = n,
                dimnames = list(sprintf("gene%04d", seq_len(n)), paste0("s", seq_along(condition))))
    y[1L, ] <- 0L
    y[2L, ] <- c(1000000L, rep(20L, 11L))
    info <- data.frame(condition, row.names = colnames(y))
    DESeqDataSetFromMatrix(y, info, ~ condition)
}

trials <- function(dataset, label, use_t) {
    fit <- DESeq(dataset, test = "Wald", fitType = "mean", betaPrior = FALSE, useT = use_t,
                 minReplicatesForReplace = Inf, quiet = TRUE)
    coef <- tail(resultsNames(fit), 1L)
    stopifnot(startsWith(coef, "condition_"))
    baseline <- DESeq2::results(fit, name = coef)
    stopifnot(any(baseline$baseMean == 0 & is.na(baseline$pvalue)))
    input <- paste0(label, ".tsv")
    df <- NULL
    if (use_t) {
        df <- mcols(fit)$tDegreesFreedom
        unfiltered <- DESeq2::results(fit, name = coef, cooksCutoff = FALSE)
        stopifnot(length(df) == nrow(fit), is.na(baseline$pvalue[2L]),
                  is.finite(unfiltered$pvalue[2L]))
    }
    write_results(baseline, input, df)
    alternatives <- c("greaterAbs", "greaterAbs2014", "greater", "less", "lessAbs")
    if (!use_t) alternatives <- c(alternatives, "greaterAbsUPSHOT")
    plan <- expand.grid(alternative = alternatives, threshold = c(0, 0.75),
                        filtering = c(TRUE, FALSE), alpha = c(0.05, 0.1),
                        stringsAsFactors = FALSE)
    plan <- subset(plan, alternative != "lessAbs" | threshold > 0)
    plan$input <- input
    plan$output <- sprintf("%s-%02d.tsv", label, seq_len(nrow(plan)))
    for (i in seq_len(nrow(plan))) {
        res <- DESeq2::results(fit, name = coef, altHypothesis = plan$alternative[i],
                               lfcThreshold = plan$threshold[i], independentFiltering = plan$filtering[i],
                               alpha = plan$alpha[i])
        stopifnot(identical(rownames(res), rownames(baseline)))
        write_results(res, plan$output[i])
    }
    plan[, c("input", "output", "alternative", "threshold", "filtering", "alpha")]
}

normal <- trials(paired_example(), "normal", FALSE)
student <- trials(unpaired_example(), "t", TRUE)
stopifnot(nrow(normal) == 44L, nrow(student) == 36L)
write_tab(rbind(normal, student), "manifest.tsv")
