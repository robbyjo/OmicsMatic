#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# R042. Recompute CLPP from independently extracted metabolic and GWAS memberships.
# Rscript --vanilla verify.R LEFT.tsv RIGHT.tsv RESULT_DIR

options(warn = 2)

read_table <- function(path, fields) {
    rows <- read.delim(path, colClasses = "character", check.names = FALSE, row.names = NULL,
                       na.strings = character(), encoding = "UTF-8", quote = "", comment.char = "",
                       fill = FALSE, blank.lines.skip = FALSE)
    if (!identical(names(rows), strsplit(fields, " ", fixed = TRUE)[[1L]]) ||
        !nrow(rows) || anyNA(rows) || any(vapply(rows, function(x) any(x == ""), logical(1))))
        stop("Check header and complete records in ", path)
    rows
}

number <- function(x) {
    if (!all(grepl("^([0-9]+[.]?[0-9]*|[.][0-9]+)([Ee][+-]?[0-9]+)?$", x)))
        stop("Expected nonnegative decimal values")
    y <- as.numeric(x)
    if (any(!is.finite(y))) stop("Expected finite values")
    y
}

flag <- function(x) {
    if (!all(x %in% c("true", "false"))) stop("Expected literal true or false")
    x == "true"
}

# A double product like 0.2 * 0.2 can land just above 0.04. For close calls only,
# multiply the original decimal digits and compare with the exact cutoff.
digits <- function(x) {
    fields <- strsplit(x, "[Ee]")[[1L]]
    exponent <- if (length(fields) == 2L) as.integer(fields[2L]) else 0L
    if (abs(exponent) > 1000L) stop("Decimal exponent outside the reference range")
    mantissa <- fields[1L]
    dot <- regexpr(".", mantissa, fixed = TRUE)[1L]
    point <- (if (dot < 0L) nchar(mantissa) else dot - 1L) + exponent
    d <- utf8ToInt(sub(".", "", mantissa, fixed = TRUE)) - 48L
    # Element 1 is the units place, element 2 the tenths place, and so on.
    c(numeric(max(1L - point, 0L)), d[seq_along(d) >= point])
}

above_cutoff <- function(left, right) {
    total <- numeric(3L)
    for (i in seq_along(left)) {
        a <- digits(left[i])
        b <- digits(right[i])
        places <- length(a) + length(b) - 1L
        if (places > length(total)) total <- c(total, numeric(places - length(total)))
        for (j in which(a != 0)) {
            slots <- seq_along(b) + j - 1L
            total[slots] <- total[slots] + a[j] * b
        }
    }
    for (j in length(total):2L) {
        total[j - 1L] <- total[j - 1L] + total[j] %/% 10
        total[j] <- total[j] %% 10
    }
    any(total[1:2] > 0) || total[3L] > 4 || (total[3L] == 4 && any(total[-(1:3)] > 0))
}

verify <- function(left, right, pairs) {
    identity <- c("trait", "cs_id", "study_id", "study_locus_id", "method", "lead")
    key <- function(x, cols) do.call(paste, c(x[cols], sep = "\t"))
    if (anyDuplicated(key(left, c("trait", "cs_id", "variant"))) ||
        anyDuplicated(key(right, c("study_id", "study_locus_id", "variant"))) ||
        anyDuplicated(key(pairs, identity))) stop("Repeated membership or pair")
    if (any(number(left$pip) > 1) || any(number(left$alpha) > 1) || any(number(right$posterior) > 1))
        stop("Membership probabilities must be in [0,1]")

    hits <- merge(left, right, by = "variant", sort = FALSE)
    if (!nrow(hits)) stop("No shared R042 variants to verify")
    id <- key(hits, identity)
    levels <- unique(id)
    group <- match(id, levels)
    index <- match(levels, key(pairs, identity))
    if (anyNA(index) || nrow(pairs) != length(levels)) stop("Credible-set pair identities differ")
    pairs <- pairs[index, ]

    posterior <- number(hits$posterior)
    marginal <- number(hits$pip) * posterior
    component <- number(hits$alpha) * posterior
    sums <- rowsum(cbind(clpp = marginal, alpha_clpp = component,
                         clpp95 = marginal * flag(hits$in95), clpp99 = marginal * flag(hits$in99)),
                   group, reorder = FALSE)
    if (any(number(pairs$shared) != tabulate(group))) stop("Shared member count differs")
    for (field in colnames(sums)) {
        if (any(abs(number(pairs[[field]]) - sums[, field]) > 1e-12))
            stop("CLPP mismatch in ", field)
    }
    passes <- function(field, raw) {
        expected <- sums[, field] > 0.04
        for (i in which(abs(sums[, field] - 0.04) <= 1e-12)) {
            use <- group == i
            expected[i] <- above_cutoff(raw[use], hits$posterior[use])
        }
        expected
    }
    if (any(flag(pairs$passes) != passes("clpp", hits$pip)) ||
        any(flag(pairs$alpha_passes) != passes("alpha_clpp", hits$alpha)))
        stop("Incorrect strict CLPP > 0.04 classification")
    invisible(TRUE)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Use Rscript --vanilla verify.R LEFT.tsv RIGHT.tsv RESULT_DIR")
left <- read_table(args[1L], "trait cs_id variant pip alpha")
right <- read_table(args[2L], "study_id study_locus_id method lead variant posterior in95 in99")
pairs <- read_table(file.path(args[3L], "pairs.tsv"),
                    paste("trait cs_id study_id study_locus_id method lead shared",
                          "clpp alpha_clpp clpp95 clpp99 passes alpha_passes"))
verify(left, right, pairs)
cat(R.version.string, "\n", sep = "")
