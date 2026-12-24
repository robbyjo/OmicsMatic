# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R check of the P054 count-to-RPKM calculation.
# KalinkaKnudsen/mfd_nitrifiers, commit 441af48a0dc34ae00b35ef1324f5b96ebad42e18
# R_scripts/01_normalising_and_aggregating_nitrifier_genes.R, lines 17-251
# SHA-256 6c0d544273d644d31e70089582fa114f22eb6497043e6e189657a79f60da7ee9
# Run with Rscript --vanilla abundance.R INPUT_DIR JAVA_DIR NEW_SUMMARY_TSV
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Expected INPUT_DIR JAVA_DIR NEW_SUMMARY_TSV")
input <- normalizePath(args[1], mustWork = TRUE)
output <- normalizePath(args[2], mustWork = TRUE)
report <- args[3]
if (file.exists(report) || !dir.exists(dirname(report))) stop("Choose a new summary file in an existing directory")

# Preserve spelling and ordering in the archived tables, including 12,939 sample columns.
table_tsv <- function(path, header = NULL) {
    lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
    if (!length(lines) || any(!nzchar(lines) | endsWith(lines, "\t")))
        stop("Missing or incomplete records in ", path)
    fields <- strsplit(lines, "\t", fixed = TRUE)
    keys <- fields[[1L]]
    if (any(!nzchar(keys)) || anyDuplicated(keys) || any(lengths(fields) != length(keys)))
        stop("Invalid column names or inconsistent width in ", path)
    if (!is.null(header) && !identical(keys, header))
        stop("Unexpected column names or order in ", path)
    matrix(unlist(fields[-1L], use.names = FALSE), nrow = length(lines) - 1L,
           ncol = length(keys), byrow = TRUE, dimnames = list(NULL, keys))
}

ids <- function(x, label) {
    if (anyNA(x) || any(!nzchar(x) | x != trimws(x)) || anyDuplicated(x))
        stop("Check repeated, padded or missing identifiers in ", label)
    x
}

numeric_values <- function(x, label, integer_only = FALSE) {
    values <- suppressWarnings(as.numeric(x))
    if (any(!is.finite(values)) || any(values < 0) ||
        (integer_only && any(values != floor(values) | values > 2^53 - 1)))
        stop("Invalid nonnegative numeric values in ", label)
    if (is.matrix(x)) dim(values) <- dim(x)
    values
}

depth <- table_tsv(file.path(input, "depth.tsv"), c("sample", "after_total_reads"))
samples <- ids(depth[, "sample"], "depth.tsv")
reads <- numeric_values(depth[, "after_total_reads"], "depth.tsv", TRUE)
keep <- reads >= 500000
if (!any(keep)) stop("No samples pass the minimum read depth")
pairs <- table_tsv(file.path(input, "pairs.tsv"), c("first", "second", "sample"))
members <- ids(c(pairs[, "first"], pairs[, "second"]), "pair members")
combined <- ids(pairs[, "sample"], "combined sample names")
if (nrow(pairs) > 0L && !identical(combined, paste0(pairs[, "first"], "_v_", pairs[, "second"])))
    stop("Combined sample identifiers differ from the authors' pairing convention")

# Keep the original per-marker column order when checking the study selection.
prefixes <- c("Root; amoA;", "Root; Nitrosococcus", "Root; o_Nitrososphaerales",
              "Root; Root_narG; Thiocapsa", "Root; cNarG_Nxr; Nitrococcus_Nitrobacter_clade",
              "Root; cNarG_Nxr; Methylomirabilis_acidimicrobia", "Root; Nitrotoga",
              "Root; periplasmic_umbrella; Nitrohelix_Nitrospina_Nitrospiraceae_cluster",
              "Root; periplasmic_umbrella; Nitrospira_umbrella",
              "Root; periplasmic_umbrella; NS_4_NS_12", "Root; periplasmic_umbrella; UBA8639")
length_aa <- c(bac_amoA = 248, arch_amoA = 216, pNXR = 1137, cNXR = 1364)
root_name <- c(bac_amoA = "Root_bac", arch_amoA = "Root_arc", pNXR = "Root_pNXR", cNXR = "Root_cNXR")

check_values <- function(path, expected, absent) {
    observed <- table_tsv(path, c("sample", colnames(expected)))
    if (!identical(observed[, "sample"], samples[keep]))
        stop("Wrong retained sample identifiers or order in ", path)
    values <- numeric_values(observed[, -1L, drop = FALSE], path)
    if (any(values[absent, , drop = FALSE] != 0)) stop("Nonzero unmatched row in ", path)
    error <- abs(values - expected)
    scaled <- error / pmax(1, abs(expected))
    if (any(scaled > 1e-12)) {
        ij <- which(scaled > 1e-12, arr.ind = TRUE)[1L, ]
        stop("RPKM mismatch in ", path, " for ", samples[keep][ij[1L]],
             " and ", colnames(expected)[ij[2L]])
    }
    c(absolute = max(0, error), scaled = max(0, scaled))
}

compare_marker <- function(marker) {
    source <- table_tsv(file.path(input, paste0(marker, "_combined_count_table_e10.txt")))
    if (ncol(source) < 2L || nrow(source) < 1L || colnames(source)[1L] != "ConsensusLineage")
        stop("Expected archived lineage-by-sample table for ", marker)
    lineages <- source[, 1L]
    lineages[lineages == "Root"] <- root_name[[marker]]
    lineages <- ids(lineages, marker)
    if (!all(startsWith(lineages, "Root"))) stop("Unexpected lineage in ", marker)
    names_in <- ids(colnames(source)[-1L], marker)
    counts <- t(numeric_values(source[, -1L, drop = FALSE], marker, TRUE))
    rownames(counts) <- names_in
    colnames(counts) <- lineages

    if (marker == "bac_amoA" && nrow(pairs)) {
        if (any(!members %in% names_in) || any(combined %in% names_in))
            stop("Unmatched or colliding bacterial sample pairs")
        sums <- counts[pairs[, "first"], , drop = FALSE] + counts[pairs[, "second"], , drop = FALSE]
        rownames(sums) <- combined
        counts <- rbind(counts[!names_in %in% members, , drop = FALSE], sums)
    }

    # The supplied depth table is already joined with the habitat metadata.
    index <- match(samples, rownames(counts))
    matched <- !is.na(index)
    folder <- file.path(output, marker)
    flags <- table_tsv(file.path(folder, "samples.tsv"),
                       c("sample", "after_total_reads", "matched", "retained"))
    if (!identical(flags[, "sample"], samples) ||
        !identical(numeric_values(flags[, "after_total_reads"], marker, TRUE), reads) ||
        !identical(flags[, "matched"], tolower(as.character(matched))) ||
        !identical(flags[, "retained"], tolower(as.character(keep))))
        stop("Sample identifiers, read depths or match/retention flags differ for ", marker)

    retained <- counts[index[keep], , drop = FALSE]
    absent <- !matched[keep]
    retained[absent, ] <- 0
    millions <- (reads[keep] / 2) / 1e6
    kb <- 3 * length_aa[[marker]] / 1000
    rpkm <- sweep(retained, 1L, millions * kb, "/")
    if (any(!is.finite(rpkm))) stop("Nonfinite reference values for ", marker)
    selected <- Reduce("|", lapply(tolower(prefixes), function(p) startsWith(tolower(lineages), p)))
    subset <- rpkm[, selected, drop = FALSE]
    all_errors <- check_values(file.path(folder, "rpkm.tsv"), rpkm, absent)
    selected_errors <- check_values(file.path(folder, "selected.tsv"), subset, absent)
    data.frame(marker = marker, raw_samples = length(names_in), count_samples = nrow(counts),
               depth_samples = length(samples), matched = sum(matched), unmatched_depth = sum(!matched),
               unmatched_counts = sum(!rownames(counts) %in% samples), retained = sum(keep),
               filtered = sum(!keep), retained_matched = sum(keep & matched),
               retained_unmatched = sum(absent), matched_zero_rows = sum(!absent & rowSums(retained) == 0),
               lineages = ncol(rpkm), values = length(rpkm), zero_fills = sum(absent) * ncol(rpkm),
               selected_lineages = ncol(subset), selected_values = length(subset),
               selected_zero_fills = sum(absent) * ncol(subset),
               max_abs_error = all_errors[["absolute"]], max_scaled_error = all_errors[["scaled"]],
               selected_max_abs_error = selected_errors[["absolute"]],
               selected_max_scaled_error = selected_errors[["scaled"]])
}

result <- do.call(rbind, lapply(names(length_aa), compare_marker))
write.table(result, file = report, row.names = FALSE, quote = FALSE, sep = "\t")
