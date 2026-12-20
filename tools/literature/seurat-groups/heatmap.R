#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla heatmap.R JAVA JAR NEWDIR
# Independent base R calculation for the two P094 ordering profiles.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Use Rscript --vanilla heatmap.R JAVA JAR NEWDIR")
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
root <- args[3]
if (file.exists(root) || !dir.create(root)) stop("Choose a new validation directory")
warning("Synthetic controls only. The original P094 accessibility matrix and complete marker lists are unavailable.",
        immediate. = TRUE, call. = FALSE)
options(digits = 17, stringsAsFactors = FALSE)

write.tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
read.tsv <- function(path) {
  read.delim(path, check.names = FALSE, colClasses = "character", row.names = NULL,
             quote = "\"", comment.char = "", na.strings = character())
}
check.table <- function(path, expected) {
  actual <- read.tsv(path)
  stopifnot(nrow(actual) == nrow(expected), all(names(expected) %in% names(actual)))
  for (key in names(expected)) {
    if (!identical(actual[[key]], as.character(expected[[key]]))) {
      stop("Unexpected ", key, " in ", path)
    }
  }
}
check.matrix <- function(path, expected) {
  actual <- read.tsv(path)
  stopifnot(identical(names(actual), c("gene", colnames(expected))),
            identical(actual$gene, rownames(expected)))
  values <- as.matrix(actual[, -1, drop = FALSE])
  storage.mode(values) <- "double"
  err <- max(abs(values - expected))
  if (!is.finite(err) || err > 1e-10) stop("Numerical discrepancy in ", path)
  err
}

# Interleave clusters out of order. Exact threshold rows and later, stronger
# markers distinguish slice_head after filtering from a fold-change ranking.
position <- rep(seq_len(34L), each = 4L)
clusters <- rep(c("D", "C", "A", "B"), 34L)
markers <- data.frame(gene = sprintf("item%03d", seq_along(position)), cluster = clusters,
                      p_val_adj = ifelse(position == 1L, 0.05, 0.01),
                      avg_log2FC = ifelse(position == 2L, 1, 1 + position / 10))
markers$gene[position == 3L & clusters %in% c("C", "A")] <- "shared"
markers$gene[position == 4L & clusters == "D"] <- "constant"
write.tsv(markers, file.path(root, "markers.tsv"))

# The input has unequal group sizes. Metadata and matrix use different cell orders.
types <- c("B", "A", "C", "D", "B", "D", "A", "C", "A", "D", "D")
meta <- data.frame(cell = paste0("column", seq_along(types)), type = types)
write.tsv(meta[rev(seq_len(nrow(meta))), ], file.path(root, "cells.tsv"))
groups <- sort(unique(types), method = "radix")
features <- rev(unique(markers$gene))
set.seed(824)
linear <- matrix(runif(length(features) * nrow(meta), 0, 50), nrow = length(features),
                 dimnames = list(features, meta$cell))
linear["constant", ] <- 0
logged <- matrix(sprintf("%.17g", log1p(linear)), nrow = nrow(linear), dimnames = dimnames(linear))
write.tsv(data.frame(gene = features, logged, check.names = FALSE), file.path(root, "log1p.tsv"))

column.order <- function(x) hclust(as.dist(1 - cor(x)), method = "ward.D2")$order
verify <- function(profile) {
  limit <- switch(profile, positional = 10L, granular = 30L)
  out <- file.path(root, profile)
  cmd <- c("-jar", shQuote(jar), "seurat-groups", "heatmap", "--profile", profile,
           "--group-by", "type", "--matrix", shQuote(file.path(root, "log1p.tsv")),
           "--cells", shQuote(file.path(root, "cells.tsv")),
           "--markers", shQuote(file.path(root, "markers.tsv")),
           "--out", shQuote(out), "--no-config", "--no-log")
  stopifnot(system2(java, cmd) == 0L)

  eligible <- with(markers, p_val_adj < 0.05 & avg_log2FC > 1)
  indices <- lapply(groups, function(g) head(which(eligible & markers$cluster == g), limit))
  kept <- unlist(indices, use.names = FALSE)
  selected <- markers[kept, c("gene", "cluster")]
  selected$rank <- sequence(lengths(indices))
  selected$source_row <- kept
  selected$chosen <- as.integer(!duplicated(selected$gene))
  ids <- unique(selected$gene)
  stopifnot(length(kept) == limit * length(groups), length(ids) == length(kept) - 1L)
  check.table(file.path(out, "memberships.tsv"), selected)

  # The original linear values give an independent mean for log1p input.
  means <- sapply(groups, function(g) rowMeans(linear[ids, types == g, drop = FALSE]))
  average.error <- check.matrix(file.path(out, "averages.tsv"), means)
  z <- t(apply(means, 1L, function(x) {
    if (sd(x) == 0) rep(0, length(x)) else as.numeric(scale(x))
  }))
  dimnames(z) <- dimnames(means)
  first <- column.order(z)
  assigned <- selected$cluster[match(ids, selected$gene)]
  stopifnot(assigned[ids == "shared"] == "A")
  blocks <- lapply(groups[first], function(home) {
    idx <- which(assigned == home)
    idx[order(z[idx, home], decreasing = TRUE)]
  })
  perm <- unlist(blocks, use.names = FALSE)
  ordered <- z[perm, first, drop = FALSE]
  # The positional notebook clusters columns again in its final plot.
  if (profile == "positional") ordered <- ordered[, column.order(ordered), drop = FALSE]
  heat.error <- check.matrix(file.path(out, "heatmap.tsv"), ordered)
  ends <- cumsum(lengths(blocks))
  starts <- c(1L, head(ends, -1L) + 1L)
  anchors <- if (profile == "positional") starts else starts + (lengths(blocks) - 1L) %/% 2L
  labels <- rep("", length(perm))
  labels[anchors] <- groups[first]
  expected <- data.frame(gene = ids[perm], assigned = assigned[perm], label = labels,
                         gap_after = as.integer(seq_along(perm) %in% head(ends, -1L)))
  check.table(file.path(out, "rows.tsv"), expected)
  data.frame(profile = profile, rows = length(ids), groups = length(groups),
             memberships = nrow(selected), max_abs_error = max(average.error, heat.error))
}

results <- rbind(verify("positional"), verify("granular"))
write.tsv(results, file.path(root, "checks.tsv"))
