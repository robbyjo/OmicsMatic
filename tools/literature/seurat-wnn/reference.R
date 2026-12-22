#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla reference.R NEW [FIRST.tsv SECOND.tsv].
# Optional paired liver reductions are read from local files. Keep all output private.
# P082 and P187 identify dimension selections only. No study records are read.
args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% c(1L, 3L)) stop("Use Rscript --vanilla reference.R NEW [FIRST.tsv SECOND.tsv]")
out <- args[[1L]]
if (file.exists(out)) stop("Choose an unused output directory")
if (!requireNamespace("Seurat", quietly = TRUE)) {
    message("SKIP3. Install Seurat 5.6.0 and its dependencies before running the comparison.")
    quit(status = 3L)
}
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat") == "5.6.0")
if (!dir.create(out, recursive = TRUE)) stop("Unable to create output directory")

write_tsv <- function(data, path) {
    for (name in names(data)) {
        x <- data[[name]]
        if (is.double(x)) {
            stopifnot(all(is.finite(x) | is.na(x)), !any(is.nan(x)))
            data[[name]] <- sprintf("%.17g", x)
        }
    }
    write.table(data, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

# Both searches include self. Seurat queries Annoy twice for each modality.
# A prefix of the wider candidate search need not equal the narrower search.
write_knn <- function(x, k, size, l2, nearest, path) {
    cells <- rownames(x)
    if (l2) x <- Seurat:::L2Norm(x)
    search <- function(width) {
        Seurat:::NNHelper(data = x, query = x, k = width, method = "annoy", metric = "euclidean")
    }
    narrow <- search(k)
    wide <- search(size)
    stopifnot(all(Indices(narrow)[, 1] == seq_len(nrow(x))),
              all(Indices(wide)[, 1] == seq_len(nrow(x))),
              all(Distances(narrow)[, 2] == nearest))
    i <- rep(seq_len(nrow(x)), each = size)
    rank <- rep(seq_len(size), times = nrow(x))
    keep <- rank <= k
    weight_cell <- rep(NA_character_, length(i))
    weight_distance <- rep(NA_real_, length(i))
    weight_cell[keep] <- cells[as.vector(t(Indices(narrow)))]
    weight_distance[keep] <- as.vector(t(Distances(narrow)))
    candidate <- cells[as.vector(t(Indices(wide)))]
    write_tsv(data.frame(cell = cells[i], rank, weight_cell, weight_distance, candidate), path)
}

write_graph <- function(graph, cells, path) {
    stopifnot(identical(rownames(graph), cells), identical(colnames(graph), cells))
    z <- methods::as(graph, "dgCMatrix")
    ij <- Matrix::summary(z)
    ij <- ij[order(ij$i, ij$j), , drop = FALSE]
    stopifnot(all(Matrix::diag(z) == 1), Matrix::isSymmetric(z, tol = 0))
    write_tsv(data.frame(cell = cells[ij$i], neighbor = cells[ij$j], weight = ij$x), path)
}

read_liver <- function(path, key) {
    x <- read.delim(path, colClasses = c("character", rep("numeric", 50)), quote = "",
                    na.strings = NULL, check.names = FALSE)
    stopifnot(ncol(x) == 51L, names(x)[1] == "cell", nrow(x) > 200L,
              all(nzchar(x[[1]])), !anyDuplicated(x[[1]]))
    y <- as.matrix(x[, -1])
    stopifnot(all(is.finite(y)))
    dimnames(y) <- list(x[[1]], paste0(key, 1:50))
    y
}

make_case <- function(name, seed, n, d1, d2, select2 = seq_len(d2),
                      k = 20L, size = 200L, l2 = TRUE, scale = 1, prune = 1 / 15) {
    dest <- file.path(out, name)
    stopifnot(dir.create(dest))
    set.seed(seed)
    if (name == "liver") {
        first <- read_liver(args[[2]], "ONE_")
        second <- read_liver(args[[3]], "TWO_")
        cells <- rownames(first)
        stopifnot(identical(cells, rownames(second)))
        n <- length(cells)
    } else {
        cells <- sprintf("C%04d", seq_len(n))
        # Two correlated reductions with cell-dependent, modality-specific variation.
        gaussian <- function(p) matrix(rnorm(n * p), nrow = n)
        shared <- gaussian(3L)
        reduction <- function(d, key, noise) {
            latent <- cbind(shared, gaussian(2L) * noise)
            x <- latent %*% matrix(rnorm(ncol(latent) * d), ncol = d) + 0.2 * gaussian(d)
            dimnames(x) <- list(cells, paste0(key, seq_len(d)))
            x
        }
        noise <- seq(0.25, 1.75, length.out = n)
        first <- reduction(d1, "ONE_", noise)
        second <- reduction(d2, "TWO_", rev(noise))
    }
    write_tsv(data.frame(cell = cells, first), file.path(dest, "first.tsv"))
    write_tsv(data.frame(cell = cells, second), file.path(dest, "second.tsv"))

    # Minimal counts only give the two reductions their assay and cell names.
    counts <- Matrix::Matrix(1, nrow = 3L, ncol = n, sparse = TRUE,
                             dimnames = list(c("A", "B", "C"), cells))
    obj <- CreateSeuratObject(counts = counts)
    obj[["other"]] <- CreateAssayObject(counts = counts)
    obj[["redone"]] <- CreateDimReducObject(embeddings = first, key = "ONE_", assay = "RNA")
    obj[["redtwo"]] <- CreateDimReducObject(embeddings = second, key = "TWO_", assay = "other")
    fit <- function(smooth) {
        FindMultiModalNeighbors(obj, reduction.list = list("redone", "redtwo"),
            dims.list = list(seq_len(d1), select2), k.nn = k, knn.range = size,
            l2.norm = l2, sd.scale = scale, prune.SNN = prune, smooth = smooth,
            modality.weight.name = c("first.weight", "second.weight"),
            return.intermediate = TRUE, verbose = FALSE)
    }
    if (name == "raw") {
        # Keep the upstream error separate from successful unsmoothed controls.
        err <- tryCatch({ fit(TRUE); NULL }, error = identity)
        if (!inherits(err, "error") || !grepl("rowSums", deparse1(conditionCall(err)), fixed = TRUE))
            stop("Seurat smoothing behavior changed. Recheck the reference before using this run.")
        writeLines(c(deparse1(conditionCall(err)), conditionMessage(err)), file.path(out, "smooth-error.txt"))
    }

    result <- fit(FALSE)
    params <- Misc(result, slot = "modality.weight")@params
    widths <- params$sigma.list
    nearest <- params$nearest.dist
    stopifnot(identical(colnames(result), cells), all(unlist(widths) > 0),
              all(unlist(nearest) > 0), sd(result$first.weight) > 0,
              max(abs(result$first.weight + result$second.weight - 1)) < 1e-12)
    write_knn(first, k, size, l2, nearest[[1]], file.path(dest, "first-knn.tsv"))
    write_knn(second[, select2, drop = FALSE], k, size, l2, nearest[[2]], file.path(dest, "second-knn.tsv"))
    weights <- data.frame(cell = cells, first = result$first.weight, second = result$second.weight,
                          nearest_first = nearest[[1]], nearest_second = nearest[[2]],
                          sigma_first = widths[[1]], sigma_second = widths[[2]])
    write_tsv(weights, file.path(dest, "weights.tsv"))
    nn <- result[["weighted.nn"]]
    stopifnot(all(dim(Indices(nn)) == c(n, k)), all(is.finite(Distances(nn))),
              all(Indices(nn) != seq_len(n)))
    neighbors <- data.frame(cell = rep(cells, each = k), rank = rep(seq_len(k), times = n),
                            neighbor = cells[as.vector(t(Indices(nn)))],
                            distance = as.vector(t(Distances(nn))))
    write_tsv(neighbors, file.path(dest, "neighbors.tsv"))
    for (graph in c("wknn", "wsnn")) {
        write_graph(result[[graph]], cells, file.path(dest, paste0(graph, ".tsv")))
    }
    message(name, " passed with ", n, " cells and ", n * k, " directed neighbors")
}

make_case("p082", 82L, 272L, 30L, 18L)
make_case("p187", 187L, 300L, 50L, 50L, select2 = 2:50)
make_case("raw", 591L, 90L, 7L, 5L, k = 8L, size = 25L, l2 = FALSE, scale = 1.4, prune = 0.2)
if (length(args) == 3L) make_case("liver", 187L, NULL, 50L, 50L, select2 = 2:50)
