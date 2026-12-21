# SPDX-License-Identifier: GPL-3.0-or-later
# Independent controls with the original R package. Use a private directory.
args <- commandArgs(TRUE)
stopifnot(length(args) == 4L)
mode <- args[1]
input <- args[2]
output <- args[3]
seed <- as.integer(args[4])
options(warn = 1, digits = 17)
if (!file.exists(input)) {
    message("SKIP3. Restore the input table or original P040 file.")
    quit(status = 3)
}
if (!requireNamespace("mclust", quietly = TRUE) ||
    as.character(packageVersion("mclust")) != "6.1.4") {
    message("SKIP3. Install mclust 6.1.4 in a private R library and retry.")
    quit(status = 3)
}
suppressPackageStartupMessages(library(mclust))
stopifnot(!dir.exists(output), dir.create(output), mode %in% c("synthetic", "study"))

if (mode == "study") {
    # The Python verifier checks the exact RDS digest before calling this code.
    # Access only the stored dense expression assay and its row labels.
    spe <- readRDS(input)
    values <- attr(attr(attr(spe, "assays"), "data"), "listData")[["exprs"]]
    labels <- rownames(values)
    if (is.null(labels)) labels <- attr(attr(attr(spe, "rowRanges"), "partitioning"), "NAMES")
    if (is.null(labels)) labels <- attr(attr(spe, "rowRanges"), "NAMES")
    stopifnot(is.matrix(values), is.numeric(values), identical(dim(values), c(40L, 870277L)),
              is.character(labels), length(labels) == 40L, !anyDuplicated(labels), all(is.finite(values)))
    rm(spe)
    invisible(gc())
    # Round-trip binary64 values through a TSV. IDs are one-based cell positions.
    f <- file(file.path(output, "cells.tsv"), "wb")
    writeLines(paste(c("id", labels), collapse = "\t"), f)
    for (i in seq.int(1L, ncol(values), by = 5000L)) {
        idx <- i:min(ncol(values), i+4999L)
        pieces <- lapply(seq_len(nrow(values)), function(j) sprintf("%.17g", values[j,idx]))
        writeLines(do.call(paste, c(list(idx), pieces, list(sep = "\t"))), f)
    }
    close(f)
} else {
    data <- read.delim(input, check.names = FALSE, quote = "", comment.char = "",
                       colClasses = "character")
    labels <- names(data)[-1L]
    values <- t(vapply(data[labels], as.numeric, numeric(nrow(data))))
}

writeLines(c(R.version.string, paste("mclust", packageVersion("mclust")), RNGkind()),
           file.path(output, "environment.txt"))
set.seed(seed)
for (j in seq_along(labels)) {
    x <- as.numeric(values[j,])
    fit <- Mclust(x, G = 2, verbose = FALSE)
    stopifnot(!is.null(fit), fit$G == 2, all(is.finite(fit$z)), is.finite(fit$bic))
    a <- fit$classification
    counts <- tabulate(a, nbins = 2L)
    stopifnot(all(counts > 0))
    means <- vapply(1:2, function(i) mean(x[a == i]), numeric(1))
    ratio <- max(means)/min(means)
    result <- data.frame(marker = labels[j], model = fit$modelName, bic = fit$bic,
                         log_likelihood = fit$loglik, class1_n = counts[1], class2_n = counts[2],
                         class1_mean = means[1], class2_mean = means[2],
                         signal = max(means), noise = min(means), snr = ratio,
                         log2_snr = suppressWarnings(log2(ratio)),
                         bic_E = fit$BIC["2","E"], bic_V = fit$BIC["2","V"])
    write.table(result, file.path(output, "summary.tsv"), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = j == 1L, append = j != 1L)
    writeBin(as.raw(a), file.path(output, paste0(j, ".bin")))
    if (mode == "synthetic")
        write.table(fit$z, file.path(output, paste0(j, ".tsv")), sep = "\t", quote = FALSE,
                    row.names = FALSE, col.names = FALSE)
}
