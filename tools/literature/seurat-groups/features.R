#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla features.R PBMC_sc.RData NEW
# Run in a private scratch directory. The output contains original expression counts.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Supply SoupX 1.6.2 PBMC_sc.RData and a new output directory")
input <- normalizePath(args[1L], mustWork = TRUE)
root <- args[2L]
if (file.exists(root)) stop("Use a new output directory")
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0",
          as.character(packageVersion("SeuratObject")) == "5.4.0")
stopifnot(Sys.setlocale("LC_COLLATE", "C") == "C")
options(Seurat.nthreads = 1L, Seurat.object.assay.version = "v5", digits = 17, stringsAsFactors = FALSE)
stopifnot(Seurat:::getThreads(verbose = FALSE) == 1L)
set.seed(1L)

write.tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
folder <- function(name) {
  path <- file.path(root, name)
  if (!dir.create(path)) stop("Unable to create case directory ", name)
  path
}
ids <- function(x) {
  stopifnot(length(x) > 0L, !anyNA(x), all(nzchar(x)), !anyDuplicated(x),
            !any(grepl("[[:space:]]", x)))
}
# Integer coordinate format without a dense copy. Preserve the input CSC order.
write.counts <- function(x, path) {
  stopifnot(inherits(x, "dgCMatrix"), all(is.finite(x@x)), all(x@x == trunc(x@x)),
            all(x@x >= 0), all(x@x <= .Machine$integer.max))
  out <- file(path, "wb")
  on.exit(close(out))
  writeLines(c("%%MatrixMarket matrix coordinate integer general",
               sprintf("%d %d %d", nrow(x), ncol(x), length(x@x))), out)
  for (lo in seq.int(1L, ncol(x), by = 100L)) {
    hi <- min(lo + 99L, ncol(x))
    if (x@p[lo] == x@p[hi + 1L]) next
    k <- seq.int(x@p[lo] + 1L, x@p[hi + 1L])
    j <- rep.int(lo:hi, diff(x@p[lo:(hi + 1L)]))
    writeLines(sprintf("%d %d %d", x@i[k] + 1L, j, as.integer(x@x[k])), out)
  }
}

# SeuratObject replaces underscores and pipes. For object checks only, use a
# reversible key for every original ID. Keys preserve the LC_COLLATE=C ordering
# for ties and use the same map for every subset of the original dataset.
keys <- function(genes) {
  ids(genes)
  sorted <- sort(genes)
  setNames(sprintf("Feature%07d", seq_along(sorted)), sorted)
}
restore <- function(feature.keys, dictionary) {
  idx <- match(feature.keys, dictionary)
  stopifnot(!anyNA(idx))
  names(dictionary)[idx]
}

# Preserve the raw matrix identities in statistics.tsv. Round-trip the Seurat
# object through its own public feature-selection method before integration.
cases <- list()
run.vst <- function(tag, x, dictionary, nfeatures = 2000L, span = 0.3, clip = NULL) {
  path <- folder(tag)
  ids(rownames(x))
  ids(colnames(x))
  stopifnot(all(rownames(x) %in% names(dictionary)))
  v <- Seurat::VST(x, nselect = nfeatures, span = span, clip = clip, verbose = FALSE)
  fields <- c("mean", "variance", "variance.expected", "variance.standardized")
  stopifnot(identical(rownames(v), rownames(x)), all(is.finite(as.matrix(v[fields]))),
            identical(v$variable, !is.na(v$rank)), sum(v$variable) == nfeatures)
  selected <- order(v$rank, na.last = NA)
  stopifnot(all(v$rank[selected] == seq_len(nfeatures)))
  # Save integer counts before introducing reversible keys for the object check.
  write.counts(x, file.path(path, "matrix.mtx"))
  writeLines(rownames(x), file.path(path, "genes.tsv"))
  writeLines(colnames(x), file.path(path, "cells.tsv"))
  rownames(x) <- unname(dictionary[rownames(x)])
  obj <- CreateSeuratObject(x, assay = "RNA", min.cells = 0, min.features = 0)
  obj[["RNA"]] <- FindVariableFeatures(obj[["RNA"]], selection.method = "vst",
                                        nfeatures = nfeatures, span = span, clip = clip, verbose = FALSE)
  m <- obj[["RNA"]][[]]
  stopifnot(identical(restore(rownames(m), dictionary), rownames(v)),
            identical(restore(VariableFeatures(obj), dictionary), rownames(v)[selected]))
  for (field in c(fields, "variable", "rank")) {
    stopifnot(identical(unname(m[[paste0("vf_vst_counts_", field)]]), unname(v[[field]])))
  }
  stats <- data.frame(feature = rownames(v), mean = sprintf("%.17g", v$mean),
                      variance = sprintf("%.17g", v$variance),
                      variance_expected = sprintf("%.17g", v$variance.expected),
                      variance_standardized = sprintf("%.17g", v$variance.standardized), rank = v$rank)
  write.tsv(stats, file.path(path, "statistics.tsv"))
  cases[[tag]] <<- data.frame(case = tag, features = nrow(x), cells = ncol(x), nfeatures = nfeatures,
                              span = span, clip = if (is.null(clip)) "auto" else as.character(clip))
  message(tag, " checked ", nrow(v), " features, ", ncol(x), " cells, ", length(x@x),
          " stored counts, ", length(selected), " selected features and ",
          sum(v$variance == 0), " constant rows")
  obj
}

integrations <- list()
integrate.features <- function(tag, objects, nfeatures, dictionary = NULL) {
  path <- folder(tag)
  selected <- Seurat::SelectIntegrationFeatures(object.list = objects, nfeatures = nfeatures, verbose = FALSE)
  if (!is.null(dictionary)) selected <- restore(selected, dictionary)
  ids(selected)
  stopifnot(length(selected) == nfeatures)
  write.tsv(data.frame(feature = selected, rank = seq_along(selected)), file.path(path, "features.tsv"))
  integrations[[tag]] <<- data.frame(case = tag, datasets = paste(names(objects), collapse = ","),
                                       nfeatures = nfeatures)
  message(tag, " selected ", length(selected), " shared features")
  selected
}

# The input has an independently pinned CRAN release and member SHA-256.
stopifnot(digest::digest(file = input, algo = "sha256") ==
          "6ce9a1348e8e8e2a578388a1b506c862cd96e7da67f26b3a308b3e762e13217e")
original <- new.env(parent = emptyenv())
stopifnot(identical(load(input, envir = original), "PBMC_sc"))
pbmc <- as(original$PBMC_sc$toc, "CsparseMatrix")
stopifnot(identical(dim(pbmc), c(33694L, 2170L)), length(pbmc@x) == 2867135L)
data("pbmc_small", package = "SeuratObject")
small <- LayerData(pbmc_small, assay = "RNA", layer = "counts")
stopifnot(identical(dim(small), c(230L, 80L)))
if (!dir.create(root)) stop("Choose a new output directory")
dict <- keys(rownames(pbmc))
invisible(run.vst("full", pbmc, dict))
# Three disjoint cell partitions with deliberately different measured gene sets.
parts <- list()
for (i in 1:3) {
  tag <- paste0("part", i)
  piece <- pbmc[seq_len(nrow(pbmc)) %% 23L != i, seq.int(i, ncol(pbmc), by = 3L), drop = FALSE]
  parts[[tag]] <- run.vst(tag, piece, dict)
}
invisible(integrate.features("pooled", parts, 2000L, dict))
invisible(run.vst("small", small, keys(rownames(small)), 40L))
invisible(run.vst("smallclip", small, keys(rownames(small)), 60L, span = 0.6, clip = 1.5))

# One high-frequency feature has a worse median rank than a lower-frequency
# feature above the cutoff. Equal medians at the boundary and an absent feature
# exercise separate decisions in the original method.
rankings <- list(custom1 = c("TieB", "CoreB", "LowA", "CoreA", "Missing", "OneA"),
                 custom2 = c("TieA", "CoreB", "LowB", "CoreA", "Missing"),
                 custom3 = c("TieA", "CoreB", "LowA", "CoreA", "Missing"),
                 custom4 = c("TieB", "OneD", "LowB", "CoreA"))
universe <- c("OneD", "OneA", "TieB", "LowB", "CoreA", "LowA", "CoreB", "TieA", "Unused", "Missing")
custom <- list()
for (tag in names(rankings)) {
  genes <- if (tag == "custom4") setdiff(universe, "Missing") else universe
  mat <- matrix(1, nrow = length(genes), ncol = 3L, dimnames = list(genes, paste0(tag, 1:3)))
  obj <- CreateSeuratObject(Matrix::Matrix(mat, sparse = TRUE))
  VariableFeatures(obj) <- rankings[[tag]]
  stopifnot(identical(VariableFeatures(obj), rankings[[tag]]), identical(rownames(obj), genes))
  custom[[tag]] <- obj
  write.tsv(data.frame(feature = genes, rank = match(genes, rankings[[tag]])),
            file.path(folder(tag), "statistics.tsv"))
}
actual <- integrate.features("tied", custom, 5L)
stopifnot(identical(actual, c("CoreB", "CoreA", "TieA", "TieB", "LowA")))
write.tsv(do.call(rbind, cases), file.path(root, "cases.tsv"))
write.tsv(do.call(rbind, integrations), file.path(root, "integration.tsv"))
meta <- c(R = R.version.string, Seurat = as.character(packageVersion("Seurat")),
          SeuratObject = as.character(packageVersion("SeuratObject")),
          Matrix = as.character(packageVersion("Matrix")),
          collation = Sys.getlocale("LC_COLLATE"), threads = getOption("Seurat.nthreads"),
          object_keys = "Temporary C-sorted Feature%07d keys in object checks only. Original IDs restored.",
          pbmc_reserved_ids = sum(grepl("[_|]", rownames(pbmc))),
          small_reserved_ids = sum(grepl("[_|]", rownames(small))))
write.tsv(data.frame(key = names(meta), value = unname(meta)), file.path(root, "reference.tsv"))
