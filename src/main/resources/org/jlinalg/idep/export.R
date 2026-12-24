# SPDX-License-Identifier: GPL-3.0-or-later
# Export the genuine iDEP 2.4.4 DESeq2 return. All scientific decisions remain upstream.
arguments <- commandArgs(trailingOnly = TRUE)
unsupported <- function(message) {
    stop(structure(list(message = message, call = NULL), class = c("unsupported_return", "error", "condition")))
}
feature_ids <- function(x, description) {
    ids <- rownames(x)
    if (is.null(ids) || anyNA(ids) || anyDuplicated(ids))
        stop(paste("Cannot join missing or duplicated feature identifiers in", description))
    ids
}
# Preserve doubles with round-trip precision and distinguish NA from NaN.
numbers <- function(x) {
    stopifnot(is.numeric(x))
    result <- sprintf("%.17g", x)
    result[is.na(x) & !is.nan(x)] <- "NA"
    result
}
write_tsv <- function(x, connection, labels, header = TRUE) {
    write.table(x, file = connection, sep = "\t", row.names = FALSE, col.names = header,
                quote = labels, qmethod = "double", na = "NA", eol = "\n")
}
source_fields <- function(actual, comparison, fields) {
    literal <- paste0(comparison, "___", fields)
    identical(actual, literal) || identical(actual, make.names(literal, unique = TRUE))
}
export_results <- function(file, destination) {
    if (file.exists(destination) || !dir.exists(dirname(destination)))
        stop("Supply a NEW output directory under an existing parent")
    saved <- readRDS(file)
    fit <- saved[["original_returns"]][["limma_value"]]
    if (!is.list(fit) || is.null(fit[["baseMean"]]) || !is.list(fit[["top_genes"]]))
        unsupported("This original return has no DESeq2 baseMean and contrast tables. Inspect its RDS and session status.")
    calls <- fit[["results"]]
    top <- fit[["top_genes"]]
    comparisons <- fit[["comparisons"]]
    if (!is.matrix(calls) || !is.numeric(calls) || nrow(calls) == 0L || ncol(calls) == 0L ||
        !is.character(comparisons) || length(top) != ncol(calls) || anyNA(comparisons) ||
        !identical(colnames(calls), comparisons) || !identical(names(top), comparisons))
        stop("Original contrast names or dimensions disagree across results, comparisons and top_genes")
    if (any(!is.na(calls) & !calls %in% c(-1, 0, 1))) stop("Unexpected original DE call")
    call_ids <- feature_ids(calls, "results")
    base <- fit[["baseMean"]]
    if (!is.data.frame(base) || ncol(base) != 1L || !is.numeric(base[[1]]) ||
        !source_fields(names(base), comparisons[1], "baseMean")) stop("Unexpected original baseMean column")
    base_ids <- feature_ids(base, "baseMean")
    staging <- tempfile(pattern = ".idep-tables-", tmpdir = dirname(destination))
    if (!dir.create(staging, mode = "0700")) stop("Cannot create staging directory")
    on.exit(unlink(staging, recursive = TRUE), add = TRUE)
    tables <- file(file.path(staging, "contrasts.tsv"), open = "wt", encoding = "UTF-8")
    opened <- TRUE
    on.exit(if (opened) close(tables), add = TRUE)
    summaries <- vector("list", length(comparisons))
    for (i in seq_along(comparisons)) {
        one <- top[[i]]
        if (!is.data.frame(one) || ncol(one) != 2L || !all(vapply(one, is.numeric, logical(1))) ||
            !source_fields(names(one), comparisons[i], c("log2FoldChange", "padj")))
            stop(sprintf("Unexpected original DESeq2 coefficient/FDR columns for contrast %d", i))
        top_ids <- feature_ids(one, paste("top_genes contrast", i))
        ids <- union(call_ids, top_ids)
        ai <- match(ids, call_ids)
        bi <- match(ids, top_ids)
        values <- calls[ai, i]
        output <- data.frame(feature = ids, contrast = comparisons[i], log2_fold_change = numbers(one[[1]][bi]),
            adjusted_p = numbers(one[[2]][bi]), call = numbers(values), contrast_index = i,
            in_call_matrix = !is.na(ai), in_statistics_table = !is.na(bi), stringsAsFactors = FALSE)
        write_tsv(output, tables, c(1, 2), header = i == 1L)
        summaries[[i]] <- data.frame(contrast_index = i, contrast = comparisons[i], features = length(ids),
            call_rows = length(call_ids), statistic_rows = length(top_ids), down = sum(values == -1, na.rm = TRUE),
            zero = sum(values == 0, na.rm = TRUE), up = sum(values == 1, na.rm = TRUE),
            unavailable_call = sum(is.na(values)), unavailable_adjusted_p = sum(is.na(one[[2]][bi])))
    }
    close(tables)
    opened <- FALSE
    write_file <- function(data, name, labels) {
        stream <- file(file.path(staging, name), open = "wt", encoding = "UTF-8")
        on.exit(close(stream))
        write_tsv(data, stream, labels)
    }
    write_file(data.frame(feature = base_ids, first_contrast = comparisons[1], base_mean = numbers(base[[1]])),
               "base-means.tsv", c(1, 2))
    write_file(do.call(rbind, summaries), "contrast-summary.tsv", 2)
    if (file.exists(destination) || !file.rename(staging, destination)) stop("Cannot publish output directory")
}
tryCatch({
    if (length(arguments) != 2L) stop("Usage: export.R complete-original-returns.rds NEW_DIRECTORY")
    export_results(arguments[1], arguments[2])
}, unsupported_return = function(e) {
    message("SKIP3. ", conditionMessage(e))
    quit(status = 3L)
}, error = function(e) {
    message("FAIL2. ", conditionMessage(e), ". Keep the original RDS and check the return shape and output path.")
    quit(status = 2L)
})
