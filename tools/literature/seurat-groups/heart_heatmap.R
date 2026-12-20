#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# RNA panels from Lazar et al. (P160), based on their analysis at 3f5eef2d.
# Used by check_heatmap.py, which verifies the source object's hash first.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
suppressPackageStartupMessages(library(Matrix))
options(digits = 17, stringsAsFactors = FALSE)
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
dest <- args[4]
stopifnot(dir.create(dest, mode = "0700"))
obj <- readRDS(args[3])
# Extract only the supplied assay layer and annotations. No Seurat package is required.
x <- attr(attr(obj, "assays")$RNA, "data")
meta <- attr(obj, "meta.data")
stopifnot(inherits(x, "dgCMatrix"), identical(dim(x), c(34008L, 22809L)),
          identical(colnames(x), rownames(meta)), !anyDuplicated(rownames(x)))
write.tsv <- function(x, path) write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE)
read.tsv <- function(path) read.delim(path, check.names = FALSE, comment.char = "", quote = "\"")
panel <- function(id, clusters, types, genes, expected) {
    idx <- which(meta$clusters_subset_split %in% clusters)
    labels <- as.character(meta$cell.types[idx])
    stopifnot(length(idx) == expected, !anyNA(labels), setequal(labels, types),
              setequal(as.character(meta$clusters_subset_split[idx]), clusters))
    data <- as.matrix(x[genes, idx, drop = FALSE])
    means <- vapply(types, function(group) {
        rowMeans(expm1(data[, labels == group, drop = FALSE]))
    }, numeric(length(genes)))
    rownames(means) <- genes
    reference <- t(scale(t(means), center = FALSE, scale = TRUE))
    ids <- paste0("c", seq_along(labels))
    colnames(data) <- ids
    # Reverse the input rows to verify restoration of notebook marker order.
    file <- function(n) file.path(dest, paste0(id, "-", n, ".tsv"))
    write.tsv(data.frame(gene = rev(genes), data[rev(genes), ], check.names = FALSE), file("data"))
    write.tsv(data.frame(cell = ids, cell.types = labels), file("meta"))
    write.tsv(data.frame(gene = genes), file("markers"))
    write.tsv(data.frame(field = "cell.types", level = types), file("levels"))
    out <- file.path(dest, id)
    cmd <- c("-Xmx1g", "-jar", shQuote(jar), "seurat-groups", "heatmap", "--profile", "heart",
             "--group-by", "cell.types", "--matrix", shQuote(file("data")), "--cells", shQuote(file("meta")),
             "--markers", shQuote(file("markers")), "--levels", shQuote(file("levels")),
             "--out", shQuote(out), "--no-log", "--no-config")
    stopifnot(system2(java, cmd) == 0L)
    get.matrix <- function(name) {
        values <- read.tsv(file.path(out, name))
        stopifnot(identical(values$gene, genes), identical(names(values)[-1], types))
        as.matrix(values[, -1])
    }
    actual <- get.matrix("heatmap.tsv")
    avg <- get.matrix("averages.tsv")
    rows <- read.tsv(file.path(out, "rows.tsv"))
    delta <- max(abs(actual - reference))
    gap <- max(abs(avg - means))
    stopifnot(identical(rows$label, genes), !any(rows$gap_after != 0), delta < 1e-12, gap < 1e-12)
    write.tsv(data.frame(panel = id, gene = rep(genes, length(types)), cell_type = rep(types, each = length(genes)),
                         java_mean = as.vector(avg), direct_mean = as.vector(means), java_score = as.vector(actual),
                         r_score = as.vector(reference)), file("comparison"))
    data.frame(panel = id, cells = length(idx), groups = length(types), values = length(actual),
               max_mean_error = gap, max_score_error = delta)
}
checks <- rbind(
    panel("D", c("19-2", "19-1", "12", "9", "14"),
          c("SAN_CM", "AVN_CM", "Cond_aCM", "Left_aCM", "Right_aCM"),
          c("SHOX2", "PRRX1", "TBX18", "ZNF385B", "TENM2", "TENM3", "TENM4", "GDF10", "SLIT2"), 4223L),
    panel("E", c("18", "4-2", "4-1", "6"), c("AVB-BB_CM", "PF_CM", "TsPF_CM", "vCM_4"),
          c("RCAN1", "IRX1", "IRX2", "IRX5", "BRINP3", "SEMA3A", "IRX3", "CSMD1", "PLXNA4"), 2449L))
write.tsv(checks, file.path(dest, "checks.tsv"))
print(checks)
