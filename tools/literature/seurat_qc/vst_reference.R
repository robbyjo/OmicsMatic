# SPDX-License-Identifier: GPL-3.0-or-later
# Offline Seurat v5.1.0 control for retained, single-layer count matrices.
# The caller verifies both source hashes before invoking this script.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) {
    stop("Usage: Rscript --vanilla vst_reference.R preprocessing5.R integration.R retained.tsv NEW nselect nfeatures")
}
if (!requireNamespace("Matrix", quietly = TRUE)) {
    message("SKIP3. Install the R Matrix package and retry.")
    quit(status = 3L)
}
suppressPackageStartupMessages(library(Matrix))
if (!identical(Sys.setlocale("LC_COLLATE", "C"), "C")) stop("C collation unavailable")
if (!all(grepl("^[1-9][0-9]*$", args[5:6])) || anyNA(as.integer(args[5:6]))) {
    stop("Supply positive integer nselect and nfeatures")
}
nselect <- as.integer(args[5])
nfeatures <- as.integer(args[6])
out <- args[4]
if (file.exists(out)) stop("Supply a new output directory")

# Evaluate only the requested function definition, without sourcing either file.
extract <- function(path, name) {
    expr <- parse(file = path, keep.source = FALSE, encoding = "UTF-8")
    hits <- Filter(function(x) {
        is.call(x) && identical(x[[1L]], as.name("<-")) &&
            identical(x[[2L]], as.name(name)) && is.call(x[[3L]]) &&
            identical(x[[3L]][[1L]], as.name("function"))
    }, as.list(expr))
    if (length(hits) != 1L) stop("Expected one definition of ", name, " in ", path)
    eval(hits[[1L]][[3L]], envir = globalenv())
}
vst <- extract(args[1], "VST.dgCMatrix")
select <- extract(args[2], "SelectIntegrationFeatures")
EmptyDF <- function(n) data.frame(row.names = seq_len(n))
`%||%` <- function(a, b) if (is.null(a)) b else a
DefaultAssay <- function(object) "RNA"
VariableFeatures <- function(object, assay = "RNA") {
    if (assay != "RNA") stop("Expected a single RNA assay")
    object$variable
}

# Independent equivalent of the two sparse variance routines in
# satijalab/seurat v5.1.0 src/data_manipulation.cpp. A compressed column
# touches each row at most once. Update those rows in parallel with plain
# double additions, maintaining increasing cell order within every row.
sparse_variance <- function(mat, mu, sd = NULL, vmax = NULL) {
    nr <- nrow(mat)
    nc <- ncol(mat)
    accum <- numeric(nr)
    standardized <- !is.null(sd)
    if (standardized) {
        if (any(!is.finite(sd)) || any(sd < 0)) stop("Invalid fitted standard deviation")
        constant <- sd == 0
        sd[constant] <- 1
    }
    for (j in seq_len(nc)) {
        start <- mat@p[j] + 1L
        end <- mat@p[j + 1L]
        if (end < start) next
        rows <- mat@i[start:end] + 1L
        delta <- mat@x[start:end] - mu[rows]
        if (standardized) delta <- pmin(vmax, delta / sd[rows])
        accum[rows] <- accum[rows] + delta * delta
    }
    zeros <- nc - tabulate(mat@i + 1L, nbins = nr)
    zero_delta <- if (standardized) -mu / sd else -mu
    result <- (accum + (zero_delta * zero_delta) * zeros) / (nc - 1L)
    if (standardized) result[constant] <- 0
    result
}
SparseRowVar2 <- function(mat, mu, display_progress) sparse_variance(mat, mu)
SparseRowVarStd <- function(mat, mu, sd, vmax, display_progress) sparse_variance(mat, mu, sd, vmax)

read_tsv <- function(path, header = FALSE) {
    read.delim(path, header = header, colClasses = "character", na.strings = character(),
               check.names = FALSE, comment.char = "", quote = "", fill = FALSE,
               fileEncoding = "UTF-8")
}
manifest <- read_tsv(args[3], TRUE)
root <- dirname(normalizePath(args[3], mustWork = TRUE))
ids <- manifest$dataset
if (!identical(names(manifest), c("dataset", "file", "genes", "cells")) ||
    !nrow(manifest) || !all(grepl("^[a-zA-Z0-9][a-zA-Z0-9_-]{0,127}$", ids)) ||
    anyDuplicated(tolower(ids)) || "features" %in% tolower(ids)) {
    stop("Use a nonempty retained.tsv with distinct portable dataset IDs, excluding features")
}

read_counts <- function(entry) {
    genes <- read_tsv(file.path(root, entry$genes))[[1L]]
    cells <- read_tsv(file.path(root, entry$cells))[[1L]]
    if (!length(genes) || length(cells) < 2L || anyDuplicated(genes) || anyDuplicated(cells) ||
        any(!nzchar(genes)) || any(!nzchar(cells))) {
        stop("Need distinct feature IDs and at least two distinct retained cells")
    }
    stream <- file(file.path(root, entry$file), "rt")
    on.exit(close(stream))
    if (!identical(readLines(stream, n = 1L), "%%MatrixMarket matrix coordinate integer general")) {
        stop("Expected integer coordinate Matrix Market counts")
    }
    repeat {
        line <- readLines(stream, n = 1L)
        if (!length(line)) stop("Missing matrix dimensions")
        if (!startsWith(line, "%")) break
    }
    dims <- scan(text = line, what = integer(), quiet = TRUE)
    if (length(dims) != 3L || anyNA(dims) || dims[1] != length(genes) ||
        dims[2] != length(cells) || dims[3] < 1L) stop("Invalid matrix dimensions or empty counts")
    x <- scan(stream, what = list(i = integer(), j = integer(), value = numeric()),
              quiet = TRUE, multi.line = FALSE, quote = "")
    if (length(x$i) != dims[3] || anyNA(x$i) || anyNA(x$j) || min(x$j) < 1L ||
        max(x$j) > dims[2] || is.unsorted(x$j) || any(!is.finite(x$value)) ||
        any(x$value <= 0) || any(x$value != floor(x$value))) {
        stop("Check matrix length, column order and positive integer counts")
    }
    p <- c(0L, cumsum(tabulate(x$j, nbins = dims[2])))
    # dgCMatrix validity checks enforce sorted, unique row indices within each column.
    methods::new("dgCMatrix", i = x$i - 1L, p = p, x = x$value, Dim = dims[1:2],
                 Dimnames = list(genes, cells))
}

save_tsv <- function(data, name) {
    dest <- file.path(out, paste0(name, ".tsv"))
    if (file.exists(dest)) stop("Refusing to replace ", dest)
    write.table(data, dest, sep = "\t", row.names = FALSE, quote = FALSE,
                na = "NA", fileEncoding = "UTF-8")
}
decimal <- function(x) {
    if (any(!is.finite(x))) stop("Nonfinite VST statistic. Inspect counts and LOESS warnings")
    sprintf("%.17g", x)
}
evaluate <- function(entry) {
    counts <- read_counts(entry)
    genes <- rownames(counts)
    stats <- vst(data = counts, nselect = nselect, verbose = FALSE)
    idx <- order(stats$rank, na.last = NA)
    if (length(idx) != min(nselect, length(genes)) ||
        !all(stats$rank[idx] == seq_along(idx))) stop("Incomplete VST ranking")
    summary <- data.frame(feature = genes, mean = decimal(stats$mean),
                          variance = decimal(stats$variance),
                          variance_expected = decimal(stats$variance.expected),
                          variance_standardized = decimal(stats$variance.standardized),
                          rank = stats$rank)
    save_tsv(summary, entry$dataset)
    message(entry$dataset, " checked ", length(genes), " features across ", ncol(counts), " cells")
    # Keep all measured row names for the cross-dataset intersection without
    # retaining any count matrix or reimplementing the upstream selection rule.
    list(RNA = data.frame(row.names = genes), variable = genes[idx])
}

if (!dir.create(out, recursive = TRUE)) stop("Cannot create ", out)
objects <- lapply(seq_len(nrow(manifest)), function(i) {
    tryCatch(evaluate(manifest[i, , drop = FALSE]),
             error = function(e) stop(ids[i], " failed. ", conditionMessage(e), call. = FALSE))
})
features <- select(object.list = objects, nfeatures = nfeatures, verbose = FALSE)
if (!length(features) || anyNA(features) || anyDuplicated(features)) {
    stop("Check overlap between measured rows and selected variable features")
}
save_tsv(data.frame(feature = features, rank = seq_along(features)), "features")
message("Reference complete. Selected ", length(features), " integration features.")
