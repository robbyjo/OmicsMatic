# SPDX-License-Identifier: GPL-3.0-or-later
# Independent development check against Seurat. No R runtime is needed by the Java scorer.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 1L)
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0",
          as.character(packageVersion("SeuratObject")) == "5.4.0")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
options(digits = 17)
new_dir <- function(d) {
  if (file.exists(d) || !dir.create(d)) stop("Choose a new output directory: ", d)
  normalizePath(d)
}
write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, quote = "\"", comment.char = "",
             na.strings = character(), stringsAsFactors = FALSE)
}
# Preserve exact binary64 inputs without densifying the entire matrix.
write_layer <- function(x, path) {
  con <- gzfile(path, "wb", compression = 1)
  on.exit(close(con))
  writeLines(paste(c("gene", colnames(x)), collapse = "\t"), con)
  for (start in seq.int(1L, nrow(x), by = 128L)) {
    ix <- start:min(start + 127L, nrow(x))
    block <- x[ix, , drop = FALSE]
    values <- matrix("0", nrow(block), ncol(block))
    nz <- summary(block)
    values[cbind(nz$i, nz$j)] <- sprintf("%.17g", nz$x)
    writeLines(paste(rownames(block), apply(values, 1, paste, collapse = "\t"), sep = "\t"), con)
  }
}

prepare <- function(tag, obj, out, sets, nbin = 24L, ctrl = NULL, seed = 1L) {
  d <- new_dir(file.path(out, tag))
  message("Preparing ", tag, " ", Sys.time())
  x <- LayerData(obj, assay = "RNA", layer = "data")
  stopifnot(inherits(x, "dgCMatrix"), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  stopifnot(identical(names(sets), c("S", "G2M")), !any(vapply(sets, anyDuplicated, 0L)))
  selected <- lapply(sets, intersect, rownames(x))
  stopifnot(all(lengths(selected) >= 2L))
  k <- if (is.null(ctrl)) min(lengths(sets)) else ctrl
  features <- data.frame(module = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE))
  write_tsv(features, file.path(d, "modules.tsv"))
  features$present <- features$gene %in% rownames(x)
  write_tsv(features, file.path(d, "coverage.tsv"))

  fitted <- Seurat::CellCycleScoring(obj, s.features = sets$S, g2m.features = sets$G2M,
                                     ctrl = ctrl, nbin = nbin, seed = seed, set.ident = FALSE)
  meta <- fitted[[]]
  stopifnot(identical(rownames(meta), colnames(x)))
  ref <- data.frame(cell = colnames(x), S.Score = meta$S.Score, G2M.Score = meta$G2M.Score,
                    Phase = meta$Phase, CC.Difference = meta$S.Score - meta$G2M.Score)
  stopifnot(all(is.finite(ref$CC.Difference)), !anyNA(ref$Phase))
  # R's write.table shortens doubles. Serialize the three reference values explicitly.
  for (key in c("S.Score", "G2M.Score", "CC.Difference")) ref[[key]] <- sprintf("%.17g", ref[[key]])
  write_tsv(ref, file.path(d, "reference.tsv"))

  # Score the same signatures using an independent replay to audit the hidden control draws.
  set.seed(seed)
  means <- Matrix::rowMeans(x)
  ranked <- means[order(means)]
  bins <- ggplot2::cut_number(ranked + rnorm(length(ranked)) / 1e30,
                              n = nbin, labels = FALSE, right = FALSE)
  names(bins) <- names(ranked)
  draws <- lapply(selected, function(gs) {
    unique(unlist(lapply(gs, function(g) {
      names(sample(bins[bins == bins[g]], k, replace = FALSE))
    }), use.names = FALSE))
  })
  for (i in 1:2) {
    score <- Matrix::colMeans(x[selected[[i]], , drop = FALSE]) -
             Matrix::colMeans(x[draws[[i]], , drop = FALSE])
    stopifnot(max(abs(score - meta[[c("S.Score", "G2M.Score")[i]]])) <= 1e-12)
  }
  write_tsv(data.frame(gene = rownames(x), bin = unname(bins[rownames(x)])), file.path(d, "bins.tsv"))
  write_tsv(data.frame(module = rep(names(draws), lengths(draws)), rank = sequence(lengths(draws)),
                       gene = unlist(draws, use.names = FALSE)), file.path(d, "controls.tsv"))
  write_tsv(data.frame(genes = nrow(x), cells = ncol(x), nbin = nbin, ctrl = k,
                       automatic = is.null(ctrl), seed = seed, missing = sum(!features$present)),
            file.path(d, "settings.tsv"))
  write_layer(x, file.path(d, "expression.tsv.gz"))
  message("Prepared ", tag, " ", Sys.time())
}

if (args[1] == "prepare") {
  if (length(args) != 4L) stop("Expected prepare KP4_RNA_DIR PBMC_sc.RData NEW")
  out <- new_dir(args[4])
  sets <- setNames(cc.genes.updated.2019[c("s.genes", "g2m.genes")], c("S", "G2M"))
  stopifnot(identical(unname(lengths(sets)), c(43L, 54L)))
  load_pbmc <- function() {
    e <- new.env(parent = emptyenv())
    load(args[3], envir = e)
    mat <- e$PBMC_sc$toc
    stopifnot(identical(dim(mat), c(33694L, 2170L)))
    NormalizeData(CreateSeuratObject(counts = mat), verbose = FALSE)
  }
  prepare("PBMC", load_pbmc(), out, sets)
  data("pbmc_small", package = "SeuratObject")
  genes <- rownames(pbmc_small)
  partial <- list(S = c(genes[c(7, 1, 2, 6)], "absentS"),
                  G2M = c(genes[c(8, 1, 10, 11, 14)], "absentG2M"))
  prepare("Partial", pbmc_small, out, partial, nbin = 5L, seed = 73L)
  prepare("Explicit", pbmc_small, out, partial, nbin = 5L, ctrl = 12L, seed = 42L)

  mat <- as(Matrix::readMM(file.path(args[2], "rna.mtx")), "CsparseMatrix")
  features <- read.delim(file.path(args[2], "features.tsv"), header = FALSE, quote = "",
                         na.strings = character(), colClasses = "character")
  cells <- readLines(file.path(args[2], "cells.tsv"))
  stopifnot(identical(dim(mat), c(36601L, 9511L)), length(mat@x) == 38723227L,
            all(mat@x > 0), !anyDuplicated(cells), !anyDuplicated(features[[1]]))
  rownames(mat) <- make.unique(features[[2]])
  colnames(mat) <- cells
  obj <- NormalizeData(CreateSeuratObject(counts = mat), normalization.method = "LogNormalize",
                       scale.factor = 10000, verbose = FALSE)
  message("Seurat dimensions: ", paste(dim(obj), collapse = " x "), " input: ", paste(dim(mat), collapse = " x "))
  stopifnot(identical(colnames(obj), cells), identical(as.integer(dim(obj)), as.integer(dim(mat))),
            identical(rownames(obj), gsub("_", "-", rownames(mat), fixed = TRUE)))
  write_tsv(data.frame(id = features[[1]], symbol = features[[2]], identifier = rownames(obj)),
            file.path(out, "kp4-identifiers.tsv"))
  prepare("KP4", obj, out, sets)
  writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
} else if (args[1] != "check") stop("Use prepare or check")

if (args[1] == "check") {
  if (length(args) != 5L) stop("Expected check JAVA JAR PREPARED_DIR NEW")
  java <- normalizePath(args[2], mustWork = TRUE)
  jar <- normalizePath(args[3], mustWork = TRUE)
  prepared <- normalizePath(args[4], mustWork = TRUE)
  stopifnot(file.exists(file.path(prepared, "session.txt")))
  out <- new_dir(args[5])
  check <- function(tag) {
    d <- file.path(prepared, tag)
    native <- file.path(out, tag)
    config <- read_tsv(file.path(d, "settings.tsv"))
    message("Checking ", tag, " ", Sys.time())
    cmd <- c("-Xmx1g", "-jar", shQuote(jar), "seurat-module", "cycle",
             "--expression", shQuote(file.path(d, "expression.tsv.gz")),
             "--modules", shQuote(file.path(d, "modules.tsv")),
             "--nbin", config$nbin, "--seed", config$seed,
             if (!config$automatic) c("--ctrl", config$ctrl),
             "--out", shQuote(native), "--no-config", "--no-log")
    stopifnot(system2(java, cmd) == 0L)
    ref <- read_tsv(file.path(d, "reference.tsv"))
    obs <- read_tsv(file.path(native, "scores.tsv"))
    stopifnot(identical(names(ref), names(obs)), identical(ref$cell, obs$cell),
              identical(ref$Phase, obs$Phase), nrow(obs) == config$cells)
    cols <- c("S.Score", "G2M.Score", "CC.Difference")
    errors <- abs(as.matrix(ref[, cols]) - as.matrix(obs[, cols]))
    stopifnot(all(is.finite(errors)), max(errors) <= 1e-12)
    bins <- read_tsv(file.path(native, "bins.tsv"))
    controls <- read_tsv(file.path(native, "controls.tsv"))
    coverage <- read_tsv(file.path(native, "features.tsv"))
    coverage$present <- as.logical(coverage$present)
    stopifnot(identical(read_tsv(file.path(d, "bins.tsv")), bins[c("gene", "bin")]),
              identical(read_tsv(file.path(d, "controls.tsv")), controls[c("module", "rank", "gene")]),
              identical(read_tsv(file.path(d, "coverage.tsv")), coverage))
    if (config$missing > 0) {
      messages <- readLines(file.path(native, "WARNINGS.md"))
      stopifnot(any(grepl("absent genes", messages, fixed = TRUE)))
    }
    data.frame(dataset = tag, config, controls = nrow(controls), G1 = sum(obs$Phase == "G1"),
               S = sum(obs$Phase == "S"), G2M = sum(obs$Phase == "G2M"),
               Undecided = sum(obs$Phase == "Undecided"), max_abs_error = max(errors))
  }
  result <- do.call(rbind, lapply(c("Partial", "Explicit", "PBMC", "KP4"), check))
  write_tsv(result, file.path(out, "comparison.tsv"))
  print(result)
}
