#!/usr/bin/env Rscript
# Independent retrieval directly from both original R objects, without the Java exchange files.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: Rscript reference_query.R RESOURCE_DIR RESOLUTION_LEDGER NEW_DIR")
if (!dir.create(args[3])) stop("Supply a new output directory")
tsv <- function(x, path) write.table(x, path, quote = FALSE, row.names = FALSE, sep = "\t", eol = "\n")
ledger <- read.delim(args[2], na.strings = c("", "NA"), colClasses = "character")
published <- subset(ledger, query_set == "figure4")
genes <- unique(published$resolved_symbol[published$original_status != "not_found" &
                                           !is.na(published$resolved_symbol)])
stopifnot(nrow(published) == 208L, length(genes) == 205L)
tsv(data.frame(gene = genes), file.path(args[3], "genes.tsv"))
grades <- LETTERS[1:5]
counts <- function(x) tabulate(match(x, genes), nbins = length(genes))
source_sign <- function(x, mode) tabulate(match(x$confidence[x$mor == mode], grades), nbins = 5L)

for (context in c("human-global", "human-pancancer")) {
    name <- if (context == "human-global") "dorothea_hs" else "dorothea_hs_pancancer"
    env <- new.env(parent = emptyenv())
    stopifnot(identical(load(file.path(args[1], paste0(name, ".rda")), envir = env), name))
    x <- as.data.frame(env[[name]])
    left <- x$tf %in% genes
    right <- x$target %in% genes
    source_tf <- counts(x$tf)
    source_target <- counts(x$target)
    for (level in seq_along(grades)) {
        out <- file.path(args[3], paste(context, grades[level], sep = "-"))
        if (!dir.create(out)) stop("Expected fresh output: ", out)
        selected <- match(x$confidence, grades) <= level
        keep <- selected & (left | right)
        rows <- x[keep, , drop = FALSE]
        rows$query_overlap <- ifelse(left[keep] & right[keep], "BOTH", ifelse(left[keep], "TF", "TARGET"))
        tsv(rows, file.path(out, "annotations.tsv"))
        source_counts <- data.frame(confidence = grades, source_positive = source_sign(x, 1),
                                    source_negative = source_sign(x, -1),
                                    selected_positive = source_sign(x[selected, ], 1),
                                    selected_negative = source_sign(x[selected, ], -1),
                                    reported_positive = source_sign(rows, 1),
                                    reported_negative = source_sign(rows, -1))
        tsv(source_counts, file.path(out, "confidence-counts.tsv"))
        pairs <- unique(rows[c("tf", "target")])
        retained_tf <- counts(rows$tf)
        retained_target <- counts(rows$target)
        status <- ifelse(retained_tf + retained_target != 0L, "MATCHED",
                         ifelse(source_tf + source_target != 0L, "BELOW_CONFIDENCE", "ABSENT"))
        summary <- data.frame(gene = genes, source_tf_rows = source_tf, source_target_rows = source_target,
                              retained_tf_rows = retained_tf, retained_target_rows = retained_target,
                              distinct_targets = counts(pairs$tf), distinct_regulators = counts(pairs$target),
                              status = status)
        tsv(summary, file.path(out, "query-summary.tsv"))
    }
}
