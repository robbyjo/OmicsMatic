# SPDX-License-Identifier: GPL-3.0-or-later
# Compare two real PBMC matrices to the installed Seurat 5.6.0 implementation.
# The workbook-derived sets are used on an independent tissue for software checks.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L) stop("Expected JAVA JAR PBMC_sc.RData signatures.tsv NEW")
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0",
          as.character(packageVersion("SeuratObject")) == "5.4.0")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
out <- args[5]
if (file.exists(out) || !dir.create(out)) stop("Use a fresh comparison directory")
write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, quote = "\"", comment.char = "",
             na.strings = character(), stringsAsFactors = FALSE)
}

# Serialize exactly enough significant figures to preserve the binary64 matrix.
# Export in row blocks so the full matrix need never be densified.
write_layer <- function(x, path) {
  con <- gzfile(path, "wb")
  on.exit(close(con))
  writeLines(paste(c("gene", colnames(x)), collapse = "\t"), con)
  for (start in seq.int(1L, nrow(x), by = 128L)) {
    idx <- start:min(start + 127L, nrow(x))
    block <- x[idx, , drop = FALSE]
    values <- matrix("0", nrow(block), ncol(block))
    nz <- summary(block)
    values[cbind(nz$i, nz$j)] <- sprintf("%.17g", nz$x)
    writeLines(paste(rownames(block), apply(values, 1, paste, collapse = "\t"), sep = "\t"), con)
  }
}

check <- function(tag, obj, sets, nbin, ctrl, seed) {
  message("Checking ", tag)
  dir <- file.path(out, tag)
  stopifnot(dir.create(dir))
  x <- LayerData(obj, assay = "RNA", layer = "data")
  stopifnot(inherits(x, "dgCMatrix"), !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  sets <- lapply(sets, unique)
  selected <- lapply(sets, function(s) s[s %in% rownames(x)])
  stopifnot(all(lengths(selected) >= 2))
  members <- data.frame(module = rep(names(sets), lengths(sets)), gene = unlist(sets, use.names = FALSE))
  members$present <- members$gene %in% rownames(x)
  write_tsv(members, file.path(dir, "coverage.tsv"))
  definitions <- file.path(dir, "modules.tsv")
  write_tsv(members[members$present, c("module", "gene")], definitions)

  # Primary comparison against the unmodified Seurat object method.
  fitted <- Seurat::AddModuleScore(obj, features = unname(selected), nbin = nbin, ctrl = ctrl,
                                  seed = seed, name = "RefScore", assay = "RNA", slot = "data")
  reference <- as.matrix(fitted[[]][, paste0("RefScore", seq_along(sets)), drop = FALSE])
  stopifnot(identical(rownames(reference), colnames(x)), all(is.finite(reference)))

  # The public API returns scores only. Replay the documented selection separately,
  # and check that replay against the original scores before using it as a control.
  set.seed(seed)
  means <- Matrix::rowMeans(x)
  ranked <- means[order(means)]
  bins <- ggplot2::cut_number(ranked + rnorm(length(ranked)) / 1e30,
                              n = nbin, labels = FALSE, right = FALSE)
  names(bins) <- names(ranked)
  draws <- lapply(selected, function(gs) {
    unique(unlist(lapply(gs, function(g) {
      names(sample(bins[bins == bins[g]], ctrl, replace = FALSE))
    }), use.names = FALSE))
  })
  replay <- vapply(seq_along(selected), function(i) {
    Matrix::colMeans(x[selected[[i]], , drop = FALSE]) -
      Matrix::colMeans(x[draws[[i]], , drop = FALSE])
  }, numeric(ncol(x)))
  replay_error <- max(abs(replay - reference))
  stopifnot(replay_error <= 1e-12)

  expr <- file.path(dir, "expression.tsv.gz")
  write_layer(x, expr)
  native <- file.path(dir, "java")
  cmd <- c("-Xmx1g", "-jar", shQuote(jar), "seurat-module", "--expression", shQuote(expr),
           "--modules", shQuote(definitions), "--nbin", nbin, "--ctrl", ctrl, "--seed", seed,
           "--out", shQuote(native), "--no-config", "--no-log")
  stopifnot(system2(java, cmd) == 0L)
  observed <- read_tsv(file.path(native, "scores.tsv"))
  groups <- read_tsv(file.path(native, "bins.tsv"))
  controls <- read_tsv(file.path(native, "controls.tsv"))
  stopifnot(identical(observed$cell, colnames(x)), identical(names(observed)[-1], names(sets)),
            identical(groups$gene, rownames(x)), identical(groups$bin, unname(bins[rownames(x)])),
            max(abs(groups$mean - means)) <= 1e-14, nrow(controls) == sum(lengths(draws)))
  for (name in names(sets)) {
    sub <- controls[controls$module == name, ]
    stopifnot(identical(sub$gene, draws[[name]]), identical(sub$rank, seq_along(draws[[name]])),
              identical(as.logical(sub$in_module), sub$gene %in% selected[[name]]))
  }
  difference <- abs(as.matrix(observed[, -1, drop = FALSE]) - reference)
  stopifnot(all(is.finite(difference)), max(difference) <= 1e-12)
  data.frame(dataset = tag, genes = nrow(x), cells = ncol(x), nbin = nbin, ctrl = ctrl,
             seed = seed, module = names(sets), supplied = lengths(sets), used = lengths(selected),
             controls = lengths(draws), max_abs_error = apply(difference, 2, max),
             replay_max_abs_error = replay_error, row.names = NULL)
}

data("pbmc_small", package = "SeuratObject")
genes <- rownames(pbmc_small)
small <- check("small", pbmc_small, list(B = genes[c(3, 5, 8, 13)], A = genes[c(8, 2, 21)]), 5L, 10L, 42L)

e <- new.env(parent = emptyenv())
load(args[3], envir = e)
mat <- e$PBMC_sc$toc
stopifnot(identical(dim(mat), c(33694L, 2170L)))
mat <- mat[Matrix::rowSums(mat > 0) >= 5, , drop = FALSE]
stopifnot(nrow(mat) == 13964L)
obj <- NormalizeData(CreateSeuratObject(counts = mat), verbose = FALSE)
sheet <- read_tsv(args[4])
sets <- split(sheet$gene, factor(sheet$module, levels = unique(sheet$module)))
stopifnot(length(sets) == 4L)
large <- check("PBMC4K", obj, sets, 24L, 100L, 1L)
obj.all <- NormalizeData(CreateSeuratObject(counts = e$PBMC_sc$toc), verbose = FALSE)
stopifnot(all(sheet$gene %in% rownames(obj.all)))
full <- check("FullPool", obj.all, sets, 24L, 100L, 1L)
write_tsv(rbind(small, large, full), file.path(out, "comparison.tsv"))
writeLines(capture.output(sessionInfo()), file.path(out, "session.txt"))
print(rbind(small, large, full))
