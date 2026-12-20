#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Synthetic controls for the P054 tables. No reads, packages or network are needed.
# Rscript --vanilla reference.R /path/to/java /path/to/omicsmatic.jar empty-directory
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply the Java executable, JAR and an existing empty directory")
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
root <- normalizePath(args[3], mustWork = TRUE)
if (!dir.exists(root) || length(list.files(root, all.files = TRUE, no.. = TRUE)))
    stop("Choose a new empty work directory")
setwd(root)
options(scipen = 999, digits = 17)
tol <- 1e-10
cat("Synthetic SingleM controls using", R.version.string, "\n")
cat("Exact IDs, headers, eligibility, counts and missing-value tokens. Absolute tolerance", tol, "for percentages.\n")

write_input <- function(x, name) {
    path <- file.path(root, name)
    write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("input %s rows=%d columns=%d bytes=%d\n", name, nrow(x), ncol(x), file.size(path)))
    path
}

read_output <- function(dir, name, header) {
    x <- read.delim(file.path(dir, name), check.names = FALSE, colClasses = "character",
                    na.strings = character(), quote = "", comment.char = "", fill = FALSE)
    if (!identical(names(x), header)) stop("Unexpected header in ", name)
    x
}

launch <- function(action, tag, inputs, status = "completed") {
    out <- file.path(root, tag)
    cmd <- c("-jar", jar, "singlem", action, inputs, "--out", out)
    log <- system2(java, shQuote(cmd), stdout = TRUE, stderr = TRUE)
    if (!is.null(attr(log, "status"))) stop(tag, " failed\n", paste(log, collapse = "\n"))
    info <- paste(readLines(file.path(out, "analysis-status.json"), warn = FALSE), collapse = "")
    info <- gsub("[[:space:]]+", "", info)
    if (!grepl(paste0('"status":"', status, '"'), info, fixed = TRUE) ||
        !grepl('"exit_code":0[,}]', info)) stop("Unexpected status for ", tag, " ", info)
    stopifnot(file.exists(file.path(out, "manifest.yaml")), file.exists(file.path(out, "WARNINGS.md")))
    if (status == "NO_RESULT" && !any(grepl("NO_RESULT", readLines(file.path(out, "WARNINGS.md")))))
        stop("Missing NO_RESULT warning for ", tag)
    cat(sprintf("command %s status=%s\n", tag, status))
    out
}

# Keep NA (undefined annotation) distinct from NaN (zero denominator in the recovery formula).
check <- function(actual, expected, field, tolerance = 0) {
    if (length(actual) != length(expected) || anyNA(actual)) stop("Invalid values in ", field)
    if (!all(actual[is.nan(expected)] == "NaN") ||
        !all(actual[is.na(expected) & !is.nan(expected)] == "NA")) stop("Missing value mismatch in ", field)
    finite <- is.finite(expected)
    value <- as.numeric(actual[finite])
    if (any(!is.finite(value))) stop("Nonfinite result in ", field)
    delta <- max(0, abs(value - expected[finite]))
    if (delta > tolerance) stop(field, " maximum absolute error ", delta, " exceeds ", tolerance)
    delta
}

# 00-merge_condensed_singlem_outputs.r merges by lineage and fills absent cells with zero.
# Synthetic names are the final sample IDs. No optional suffix removal is needed.
taxonomy <- c("Root", "Root; d__Bacteria; g__A", "Root; d__Archaea; s__B",
              "Root; d__Bacteria; s__", "Root; d__Bacteria; s__C")
coverage <- cbind(
    thirds       = c(20, 0, 20, 0, 20),
    boundary     = c(10, 22, 3, 15, 0),
    zero         = c(0, 0, 0, 0, 0),
    below_depth  = c(0, 0, 49.875, 0, 0),
    below_bases  = c(0, 50, 50, 0, 0),
    unclassified = c(0, 120, 0, 0, 0),
    profile_only = c(0, 0, 11, 0, 69),
    both_low     = c(1, 0, 2, 0, 0))
rownames(coverage) <- taxonomy
meta <- data.frame(flat_name = c("below_bases", "boundary", "metadata_only", "both_low",
                                 "thirds", "zero", "unclassified", "below_depth"),
                   after_total_bases = c(999999999, 1e9, 2e9, 4, 4e9, 1e9, 1e9, 3e9))
metadata <- write_input(meta, "sample metadata.tsv")
wide <- data.frame(Lineage = taxonomy, coverage, row.names = NULL, check.names = FALSE)
long <- do.call(rbind, lapply(colnames(coverage), function(id) {
    i <- which(coverage[, id] > 0)
    if (!length(i)) i <- 1L
    data.frame(sample = id, coverage = coverage[i, id], taxonomy = taxonomy[i], row.names = NULL)
}))

# 01-Figure5ab.R distinguishes the ratio of column sums from the sum of rounded percentages.
species <- grepl("s__", taxonomy, fixed = TRUE)
total <- colSums(coverage)
named <- colSums(coverage[species, , drop = FALSE])
relative <- round(sweep(coverage, 2, total, "/") * 100, digits = 8)
fraction <- colSums(relative[species, , drop = FALSE])
annotation <- 100 * (named / total)
fraction[total == 0] <- annotation[total == 0] <- NA_real_
ids <- colnames(coverage)
bases <- meta$after_total_bases[match(ids, meta$flat_name)]
keep <- !is.na(bases) & total >= 50 & bases / 1e6 >= 1000
stopifnot(identical(ids[keep], c("thirds", "boundary", "unclassified")),
          abs(fraction["thirds"] - annotation["thirds"]) > tol)
extra <- which(!meta$flat_name %in% ids)
pooled <- 100 * sum(named[keep]) / sum(total[keep])
average <- mean(annotation[keep])
stopifnot(abs(pooled - average) > 1)

known <- function(table, tag) {
    path <- write_input(table, paste0(tag, ".tsv"))
    out <- launch("known", tag, c("--profiles", path, "--samples", metadata))
    x <- read_output(out, "fractions.tsv", c("flat_name", "root_coverage", "species_coverage",
                     "species_annotation", "speciesfrac", "after_total_bases", "retained"))
    stopifnot(identical(x$flat_name, c(ids, meta$flat_name[extra])),
              identical(x$retained, tolower(unname(c(keep, rep(FALSE, length(extra)))))))
    pad <- function(v) c(v, rep(NA_real_, length(extra)))
    check(x$root_coverage, pad(total), "root_coverage")
    check(x$species_coverage, pad(named), "species_coverage")
    check(x$after_total_bases, c(bases, meta$after_total_bases[extra]), "after_total_bases")
    errors <- c(check(x$species_annotation, pad(annotation), "species_annotation", tol),
                check(x$speciesfrac, pad(fraction), "speciesfrac", tol))
    summary <- read_output(out, "summary.tsv", c("metric", "value"))
    stopifnot(!anyDuplicated(summary$metric))
    values <- setNames(summary$value, summary$metric)
    labels <- if ("taxonomy" %in% names(table)) table$taxonomy else table$Lineage
    counts <- c(input_rows = nrow(table), species_rows = sum(grepl("s__", labels, fixed = TRUE)),
                empty_species_rows = sum(endsWith(labels, "s__")), profile_samples = length(ids),
                metadata_samples = nrow(meta), profile_only = sum(is.na(bases)), metadata_only = length(extra),
                zero_coverage = sum(total == 0), below_coverage = sum(total < 50),
                below_bases = sum(bases < 1e9, na.rm = TRUE), retained_samples = sum(keep))
    check(values[names(counts)], counts, "summary counts")
    errors <- c(errors, check(values[c("pooled_percent", "average_percent")],
                              c(pooled, average), "summary percentages", tol))
    cat(sprintf("%s samples=%d retained=%d summary_counts=%d pooled=%.12f mean=%.12f max_error=%.3g\n",
                tag, nrow(x), sum(keep), length(counts), pooled, average, max(errors)))
}
known(wide, "wide")
known(long, "long")

# 02-SIFigS7.R pools domain counts within sample before taking the percentage.
# Keep actual sample names in first-observed order and exclude SingleM summary records.
domain <- c("d__Archaea", "d__Bacteria")
appraisal <- data.frame(sample = rep(c("Z9", "A2", "zero", "M3"), each = 2),
                        domain = rep(domain, 4), num_binned = c(9, 3, 0, 7, 0, 0, 0, 0),
                        num_not_found = c(1, 27, 0, 1, 0, 0, 7, 12))
denom <- appraisal$num_binned + appraisal$num_not_found
appraisal$percent_binned <- ifelse(denom == 0, 0, 100 * appraisal$num_binned / denom)
with_totals <- appraisal
for (d in domain) {
    rows <- appraisal[appraisal$domain == d, ]
    b <- sum(rows$num_binned)
    m <- sum(rows$num_not_found)
    avg <- mean(rows$percent_binned[rows$num_binned + rows$num_not_found > 0])
    with_totals <- rbind(with_totals, data.frame(sample = c("total", "average"), domain = d,
                         num_binned = c(b, b / nrow(rows)), num_not_found = c(m, m / nrow(rows)),
                         percent_binned = c(100 * b / (b + m), avg)))
}

recovery <- function(input, tag) {
    rows <- input[!input$sample %in% c("total", "average"), ]
    ids <- unique(rows$sample)
    pool <- function(x) vapply(ids, function(id) sum(x[rows$sample == id], na.rm = TRUE), numeric(1))
    binned <- pool(rows$num_binned)
    missing <- pool(rows$num_not_found)
    total <- binned + missing
    expected <- 100 * binned / total
    for (field in c("num_binned", "num_not_found"))
        input[[field]] <- ifelse(input$sample == "average", sprintf("%.1f", input[[field]]),
                                 sprintf("%.0f", input[[field]]))
    input$percent_binned <- sprintf("%.1f", input$percent_binned)
    path <- write_input(input, paste0(tag, ".tsv"))
    status <- if (all(total == 0)) "NO_RESULT" else "completed"
    out <- launch("recovery", tag, c("--appraisal", path), status)
    x <- read_output(out, "recovery.tsv", c("sample", "total_num_binned", "total_num_not_found",
                                         "total", "prokaryotic_cov"))
    stopifnot(identical(x$sample, ids))
    check(x$total_num_binned, binned, "total_num_binned")
    check(x$total_num_not_found, missing, "total_num_not_found")
    check(x$total, total, "total")
    error <- check(x$prokaryotic_cov, expected, "prokaryotic_cov", tol)
    summary <- read_output(out, "summary.tsv", c("metric", "value"))
    stopifnot(!anyDuplicated(summary$metric))
    values <- setNames(summary$value, summary$metric)
    finite <- expected[is.finite(expected)]
    check(values[c("samples", "estimable_samples", "zero_coverage")],
          c(length(ids), length(finite), sum(total == 0)), "recovery counts")
    stats <- c(if (length(finite)) mean(finite) else NaN,
               if (length(finite)) median(finite) else NaN,
               if (length(finite) > 1) sd(finite) else NaN)
    error <- max(error, check(values[c("mean_percent", "median_percent", "sd_percent")],
                              stats, "recovery summary", tol))
    cat(sprintf("%s samples=%d summary_rows_excluded=%d zero_denominators=%d max_error=%.3g\n",
                tag, length(ids), nrow(input) - nrow(rows), sum(total == 0), error))
}
recovery(appraisal, "plain")
recovery(with_totals, "summaries")
recovery(appraisal[appraisal$sample == "Z9", ], "singleton")
recovery(appraisal[appraisal$sample == "zero", ], "empty")
cat("PASS. Both known layouts and all four recovery controls agree with base R.\n")
