# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check of the P027 C. elegans RIP-seq calculation on all released windows.
# Rscript --vanilla compare.R INPUTS_DIR JAVA_OUT_DIR NEW_SUMMARY_TSV
# Source: RIP_seq_targets.R, SHA-256
# 4871f18135bbe4af9d49ae9dd18ca0e783e4d91c608a97461a9e74949145eef9
# The authors' script assumes existing 'filtered' and 'df' objects. We sum num_overlap
# by window-label prefix and retain every gene, including zero totals. We interpret
# the plotting cutoff log2FC > 1 as log2(ratio_F_nt) > 1. Neither the missing input
# filter nor the limma analysis is inferred here.

check <- function(ok, message) {
    if (!isTRUE(ok)) stop(message, call. = FALSE)
}

read_tsv <- function(path, columns) {
    # Reading gzip through base R avoids an implicit R.utils dependency in fread.
    con <- if (endsWith(path, ".gz")) gzfile(path, "rt") else file(path, "rt")
    on.exit(close(con))
    lines <- readLines(con, warn = TRUE)
    check(length(lines) > 1L && identical(lines[1L], paste(columns, collapse = "\t")),
          paste("Missing records or incorrect header in", basename(path)))
    tab <- data.table::fread(text = lines, header = TRUE, sep = "\t", quote = "",
                             colClasses = "character", na.strings = NULL,
                             strip.white = FALSE, showProgress = FALSE, nThread = 1L)
    check(identical(names(tab), columns) && nrow(tab) == length(lines) - 1L && !anyNA(tab),
          paste("Invalid records in", basename(path)))
    tab
}

as_count <- function(x, label) {
    check(all(grepl("^(0|[1-9][0-9]*)$", x, perl = TRUE)), paste("Expected integer", label))
    v <- as.numeric(x)
    check(all(is.finite(v) & v <= .Machine$integer.max), paste("Out of range", label))
    v
}

source_counts <- function(inputs, columns) {
    sample_names <- c("notag_input_r1", "notag_input_r2", "AKAP17_input_r1", "AKAP17_input_r2",
                      "notag_ip_r1", "notag_ip_r2", "AKAP17_ip_r1", "AKAP17_ip_r2")
    filenames <- sprintf("GSM%d_%s_window_coverage.txt.gz", 9101487:9101494, sample_names)
    fields <- c("chrom", "start", "end", "window_label", "score", "strand",
                "num_overlap", "bp_covered", "length", "coverage_fraction")
    # These sample totals guard against swapping or truncating the released controls.
    expected_totals <- c(221541292, 202765460, 179158650, 233697029,
                         13784632, 13678133, 19607634, 18303857)
    for (i in seq_along(filenames)) {
        x <- read_tsv(file.path(inputs, filenames[i]), fields)
        if (i == 1L) {
            check(nrow(x) == 712244L && !anyDuplicated(x$window_label) &&
                  all(grepl("^.+_win[1-9][0-9]*$", x$window_label, perl = TRUE)),
                  "Invalid or incomplete P027 window labels")
            check(all(nzchar(x$chrom)) && all(x$strand %in% c("+", "-")) &&
                  all(x$score == "0"), "Invalid P027 features")
            fixed <- as.list(x)[1:6]
            group <- sub("_win[0-9]+$", "", x$window_label, perl = TRUE)
            genes <- unique(group)
            check(length(genes) == 46905L, "Incomplete P027 gene set")
            counts <- matrix(0, nrow = length(genes), ncol = length(columns),
                             dimnames = list(genes, columns))
        } else {
            check(identical(fixed, as.list(x)[1:6]), paste("Window mismatch in", filenames[i]))
        }
        width <- as_count(x$length, "length")
        covered <- as_count(x$bp_covered, "bp_covered")
        overlap <- as_count(x$num_overlap, "num_overlap")
        check(all(as_count(x$end, "end") - as_count(x$start, "start") == width) &&
              all(width > 0 & covered <= width & ((overlap == 0) == (covered == 0))),
              paste("Invalid window measurements in", filenames[i]))
        fraction <- as.numeric(x$coverage_fraction)
        check(all(is.finite(fraction) & fraction >= 0 & fraction <= 1 &
                  abs(fraction - covered / width) <= 1e-7),
              paste("Invalid coverage fraction in", filenames[i]))
        summed <- rowsum(matrix(overlap, ncol = 1L), group, reorder = FALSE)
        check(identical(rownames(summed), genes) && sum(summed) == expected_totals[i] &&
              all(summed < .Machine$integer.max), paste("Invalid gene totals in", filenames[i]))
        counts[, i] <- summed[, 1L]
    }
    list(counts = counts, windows = length(group))
}

# DESeq2 default median ratios on the two strictly positive columns in calc_enrich_pc.
# Compute each pair independently, without pooling the eight libraries.
pair_enrichment <- function(counts) {
    adjusted <- counts + 1
    logged <- log(adjusted)
    factors <- exp(apply(logged - rowMeans(logged), 2L, median))
    normalized <- sweep(adjusted, 2L, factors, "/")
    list(factors = factors, enrichment = normalized[, 2L] / normalized[, 1L])
}

main <- function(args) {
    check(length(args) == 3L, "Usage: Rscript --vanilla compare.R INPUTS_DIR JAVA_OUT_DIR NEW_SUMMARY_TSV")
    check(!file.exists(args[3L]), "Summary destination already exists")
    check(requireNamespace("data.table", quietly = TRUE), "Install data.table before verification")
    options(warn = 2)
    source_file <- file.path(args[1L], "RIP_seq_targets.R")
    check(file.exists(source_file) &&
          unname(tools::md5sum(source_file)) == "f81e8ebbbcac82f932fae064eb19e6ea",
          "Supply the unchanged P027 analysis script")
    count_names <- c("ntinput1_count", "ntinput2_count", "Finput1_count", "Finput2_count",
                     "ntip1_count", "ntip2_count", "Fip1_count", "Fip2_count")
    pairs <- c("nt1", "nt2", "F1", "F2")
    enrich_names <- paste0(pairs, "_enrich")
    score_names <- c("ratio_F_nt", "reproducibility", "final_score")
    src <- source_counts(args[1L], count_names)
    counts <- src$counts
    result <- read_tsv(file.path(args[2L], "enrichment.tsv"),
                       c("gene", count_names, enrich_names, score_names, "passes"))
    check(identical(result$gene, rownames(counts)), "Java gene identities or order differ")
    for (key in count_names) {
        check(all(as_count(result[[key]], key) == counts[, key]), paste("Count mismatch in", key))
    }
    reference <- lapply(seq_along(pairs), function(i) pair_enrichment(counts[, c(i, i + 4L)]))
    size <- do.call(rbind, lapply(reference, function(pair) unname(pair$factors)))
    enrich <- do.call(cbind, lapply(reference, function(pair) pair$enrichment))
    ratio <- rowMeans(enrich[, 3:4]) / rowMeans(enrich[, 1:2])
    concordance <- function(a, b) pmax(0, 1 - abs(log2(a) - log2(b)))
    reproducibility <- concordance(enrich[, 1L], enrich[, 2L]) *
                       concordance(enrich[, 3L], enrich[, 4L])
    scores <- cbind(ratio, reproducibility, ratio * reproducibility)
    passes <- ratio > 2 & reproducibility > 0.55
    check(identical(result$passes, unname(ifelse(passes, "true", "false"))),
          "Java threshold decisions differ")
    size_names <- c("input_factor", "ip_factor")
    factors <- read_tsv(file.path(args[2L], "size-factors.tsv"), c("pair", size_names))
    check(identical(factors$pair, pairs), "Size-factor pair order differs")

    compare <- function(observed, columns, expected) {
        values <- vapply(columns, function(k) as.numeric(observed[[k]]), numeric(nrow(observed)))
        check(all(is.finite(values)) && all(is.finite(expected)), "Nonfinite comparison value")
        error <- abs(values - expected)
        scaled <- error / pmax(1, abs(expected))
        if (max(scaled) > 5e-12) {
            worst <- arrayInd(which.max(scaled), dim(scaled))
            stop(sprintf("Mismatch at row %d in %s", worst[1L], columns[worst[2L]]), call. = FALSE)
        }
        c(max(error), max(scaled))
    }
    f <- compare(factors, size_names, size)
    e <- compare(result, enrich_names, enrich)
    s <- compare(result, score_names, scores)
    metrics <- c(genes = nrow(counts), windows = src$windows, passes = sum(passes),
                 count_values = length(counts), enrichment_values = length(enrich),
                 size_factors = length(size), max_size_factor_abs_error = f[1L],
                 max_enrichment_abs_error = e[1L], max_score_abs_error = s[1L],
                 max_abs_error = max(f[1L], e[1L], s[1L]), max_scaled_error = max(f[2L], e[2L], s[2L]))
    summary_path <- file.path(args[2L], "summary.tsv")
    if (file.exists(summary_path)) {
        totals <- read_tsv(summary_path, c("metric", "value"))
        check(!anyDuplicated(totals$metric), "Duplicate summary metric")
        idx <- match(c("windows", "output_rows", "passes"), totals$metric)
        check(!anyNA(idx) &&
              all(as_count(totals$value[idx], "summary") == metrics[c("windows", "genes", "passes")]),
              "Java summary counts differ")
    }
    lines <- c("metric\tvalue", paste(names(metrics), sprintf("%.17g", metrics), sep = "\t"))
    out <- file(args[3L], "wx")
    on.exit(close(out))
    writeLines(lines, out)
}

main(commandArgs(trailingOnly = TRUE))
