#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Recompute R038 credible-set sizes, spans and member PIP quantiles from Supplementary Data.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Use Rscript --vanilla verify.R INPUT.tsv.gz RESULT_DIR")
options(warn = 2)

read_table <- function(file, fields, classes = "character") {
    x <- read.delim(file, colClasses = classes, check.names = FALSE, row.names = NULL,
                    na.strings = character(), quote = "", comment.char = "", fill = FALSE,
                    encoding = "UTF-8")
    if (!identical(names(x), strsplit(fields, " ", fixed = TRUE)[[1L]]) || !nrow(x) ||
        anyNA(x) || any(vapply(x, function(v) any(v == ""), logical(1))))
        stop("Check header and complete records in ", file)
    x
}

# Retain the literal NA marker. Skip unused columns and keep identifiers as strings.
classes <- rep("NULL", 13L)
classes[c(1:5, 10L, 13L)] <- "character"
input <- read_table(args[1L], "CS_SNP PIP Component trait loci variant_loci Set", classes)
sets <- read_table(file.path(args[2L], "sets.tsv"),
                   "Set trait loci Component variant_loci members span_bp status size_group span_group_kb")
qq <- read_table(file.path(args[2L], "quantiles.tsv"), "Set variant_loci quantile pip")

key <- function(x) paste(x$Set, x$trait, x$loci, x$Component, sep = "\t")
id <- key(input)
first <- which(!duplicated(id))
group <- match(id, id[first])
present <- input$Component != "NA"
stopifnot(identical(present, input$CS_SNP != "NA"), identical(present, input$PIP != "NA"),
          all(input$variant_loci == input$variant_loci[first][group]),
          !anyDuplicated(paste(group, input$CS_SNP, sep = "\t")))
locus <- with(input[first, ], paste(Set, trait, loci, sep = "\t"))
if (any(locus[!present[first]] %in% locus[present[first]]))
    stop("Found both a missing-set marker and real components for a locus")
output_key <- key(sets)
idx <- match(id[first], output_key)
stopifnot(!anyDuplicated(output_key), nrow(sets) == length(first), !anyNA(idx))
sets <- sets[idx, ]

# Sorting once keeps each component contiguous, even for interleaved input rows.
members <- group[present]
sizes <- tabulate(members, nbins = length(first))
position <- as.numeric(sub("^[^:]+:([0-9]+):.+$", "\\1", input$CS_SNP[present]))
stopifnot(all(is.finite(position)), all(position > 0))
position <- position[order(members, position, method = "radix")]
ok <- sizes > 0L
last <- cumsum(sizes)[ok]
span <- position[last] - position[last - sizes[ok] + 1L]
stopifnot(all(sets$variant_loci == input$variant_loci[first]),
          all(sets$status == ifelse(ok, "OK", "NO_CS")),
          all(as.numeric(sets$members) == sizes),
          all(sets$span_bp[!ok] == "NA"), all(as.numeric(sets$span_bp[ok]) == span))

# Every real member contributes, including variants appearing in several components.
panel <- function(x) paste(x$Set, x$variant_loci, sep = "\t")
source_panel <- panel(input)[present]
reported_panel <- panel(qq)
pip <- as.numeric(input$PIP[present])
stopifnot(all(is.finite(pip)), all(pip >= 0 & pip <= 1), setequal(source_panel, reported_panel))
grid <- (10:990) / 1000
for (p in unique(source_panel)) {
    rows <- qq[reported_panel == p, ]
    q <- as.numeric(rows$quantile)
    stopifnot(length(q) == length(grid), !anyDuplicated(q), all(abs(sort(q) - grid) < 1e-15))
    expected <- quantile(pip[source_panel == p], probs = grid, type = 7, names = FALSE)
    actual <- as.numeric(rows$pip)[order(q)]
    if (any(!is.finite(actual)) || any(abs(actual - expected) > 2e-13))
        stop("PIP quantile mismatch in ", p)
}
cat(R.version.string, "\n", sep = "")
