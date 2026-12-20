#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# P160 marker means in the authors' cardiomyocyte data. Keep inputs local.
# Rscript --vanilla heart.R JAVA JAR cardiomyocytes02.rds NEWDIR [Seurat_4.3.0.1.tar.gz SeuratObject_4.1.3.tar.gz]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4L, 6L))
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
path <- normalizePath(args[3], mustWork = TRUE)
dest <- args[4]
stopifnot(!file.exists(dest), file.info(path)$size == 720987286,
          digest::digest(file = path, algo = "sha256") ==
          "99a9b2c8e0f839083fbab0c93d2883f72cf0f44b61c8d34079ba0a158bbdd9f9")
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0")
options(digits = 17, stringsAsFactors = FALSE)
obj <- readRDS(path)
stopifnot(dir.create(dest, mode = "0700"))
write.tsv <- function(x, path) {
    write.table(x, path, sep = "\t", row.names = FALSE, quote = FALSE)
}
read.tsv <- function(path) {
    read.delim(path, check.names = FALSE, comment.char = "", quote = "\"",
               colClasses = "character", na.strings = character())
}
# The study's analysis notebook defines two panels by cluster membership.
# It groups the selected cells by their annotated cell types, then applies
# uncentered scaling separately for display. Compare the unscaled means.
panels <- list(
    D = list(clusters = c("19-2", "19-1", "12", "9", "14"),
             types = c("SAN_CM", "AVN_CM", "Cond_aCM", "Left_aCM", "Right_aCM"),
             markers = c("SHOX2", "PRRX1", "TBX18", "ZNF385B", "TENM2", "TENM3", "TENM4", "GDF10", "SLIT2")),
    E = list(clusters = c("18", "4-2", "4-1", "6"),
             types = c("AVB-BB_CM", "PF_CM", "TsPF_CM", "vCM_4"),
             markers = c("RCAN1", "IRX1", "IRX2", "IRX5", "BRINP3", "SEMA3A", "IRX3", "CSMD1", "PLXNA4"))
)

# Load only the named function definitions from checksum-pinned CRAN releases.
# Other dependencies and class registration come from the installed packages.
# This is a replay of selected functions, not an installation of the older stack.
historical <- length(args) == 6L
if (historical) {
    stopifnot(digest::digest(file = args[5], algo = "sha256") == "a42b32447e7a98875bda3002936fe8d901f42b3142460d4ed4ef6c56d1e48b12")
    lib <- new.env(parent = asNamespace("Seurat"))
    load.methods <- function(archive, member, ids, envir) {
        target <- tempdir()
        untar(archive, files = member, exdir = target, tar = "internal")
        ast <- parse(file.path(target,member))
        for (node in ast) {
            if (is.call(node) && identical(node[[1]], as.name("<-")) && is.symbol(node[[2]]) &&
               as.character(node[[2]]) %in% ids && is.call(node[[3]]) &&
               identical(node[[3]][[1]], as.name("function"))) eval(node, envir)
        }
        stopifnot(all(ids %in% ls(envir, all.names = TRUE)))
    }
    load.methods(args[5], "Seurat/R/utilities.R", c("AverageExpression", "PseudobulkExpression", "Sweep", "IsMatrixEmpty"), lib)
    stopifnot(digest::digest(file = args[6], algo = "sha256") == "585d2754f6165a367f0f458523f0a25d4d4160c929c931b27c5603cc6bd986d3")
    load.methods(args[6], "SeuratObject/R/generics.R", c("GetAssayData", "FetchData"), lib)
    load.methods(args[6], "SeuratObject/R/assay.R", "GetAssayData.Assay", lib)
    load.methods(args[6], "SeuratObject/R/seurat.R", c("GetAssayData.Seurat", "FilterObjects", "FetchData.Seurat"), lib)
} else {
    warning("SKIPPED Seurat 4.3.0.1 comparison. Supply both pinned CRAN archives for this check.")
}

compare <- function(panel) {
    spec <- panels[[panel]]
    select <- obj$clusters_subset_split %in% spec$clusters
    stopifnot(!anyNA(select), setequal(as.character(obj$clusters_subset_split[select]), spec$clusters))
    dat <- obj[, select]
    types <- as.character(dat$cell.types)
    stopifnot(!anyNA(types), setequal(types, spec$types))
    reference <- Seurat::AverageExpression(dat, assays = "RNA", features = spec$markers,
                                           group.by = "cell.types", layer = "data")$RNA
    x <- as.matrix(LayerData(dat, assay = "RNA", layer = "data")[spec$markers, , drop = FALSE])
    stopifnot(identical(rownames(x), spec$markers), identical(colnames(x), colnames(dat)),
              all(is.finite(x)), setequal(rownames(reference), spec$markers))
    # Compare by original type too. The historical labels contain underscores.
    manual <- vapply(spec$types, function(label) {
        rowMeans(expm1(x[, types == label, drop = FALSE]))
    }, numeric(length(spec$markers)))
    renamed <- gsub("_", "-", spec$types, fixed = TRUE)
    stopifnot(!anyDuplicated(renamed), setequal(colnames(reference), renamed))
    expected <- as.matrix(reference[spec$markers, renamed, drop = FALSE])
    original <- matrix(NA_real_, nrow(expected), ncol(expected))
    if (historical) {
        legacy <- lib$AverageExpression(dat, assays = "RNA", group.by = "cell.types",
                                        features = spec$markers)$RNA
        stopifnot(setequal(rownames(legacy), spec$markers), setequal(colnames(legacy), spec$types))
        original <- as.matrix(legacy[spec$markers, spec$types, drop = FALSE])
    }
    # Local sequential IDs suffice for the selected matrix and its metadata.
    ids <- paste0("c", seq_along(types))
    colnames(x) <- ids
    input <- file.path(dest, paste0(panel, "-data.tsv"))
    meta <- file.path(dest, paste0(panel, "-cells.tsv"))
    write.tsv(data.frame(gene = rownames(x), x, check.names = FALSE), input)
    write.tsv(data.frame(cell = ids, cell.types = types), meta)
    dir <- file.path(dest, panel)
    cmd <- c("-Xmx1g", "-jar", shQuote(jar), "seurat-groups", "average",
             "--matrix", shQuote(input), "--cells", shQuote(meta), "--group-by", "cell.types",
             "--layer", "data", "--out", shQuote(dir), "--no-config", "--no-log")
    stopifnot(system2(java, cmd) == 0)
    groups <- read.tsv(file.path(dir, "groups.tsv"))
    result <- read.tsv(file.path(dir, "averages.tsv"))
    stopifnot(identical(names(groups), c("group", "cells", "cell.types")),
              !anyDuplicated(groups$group), setequal(groups$group, renamed),
              identical(result$gene, spec$markers), identical(names(result), c("gene", groups$group)))
    groups <- groups[match(renamed, groups$group), , drop = FALSE]
    sizes <- as.integer(table(factor(types, levels = spec$types)))
    stopifnot(identical(groups$cell.types, spec$types), identical(as.integer(groups$cells), sizes))
    actual <- as.matrix(result[, renamed, drop = FALSE])
    storage.mode(actual) <- "double"
    delta <- max(abs(actual - expected))
    independent <- max(abs(actual - manual))
    stopifnot(is.finite(delta), is.finite(independent), delta < 1e-12, independent < 1e-12)
    old.error <- max(abs(actual - original))
    if (historical) stopifnot(is.finite(old.error), old.error < 1e-12)
    # R stores matrices by column. Preserve the paper's display order.
    report <- data.frame(panel = panel, cell_type = rep(spec$types, each = nrow(actual)),
                         cells = rep(sizes, each = nrow(actual)), gene = rep(spec$markers, ncol(actual)),
                         java_mean = as.vector(actual), seurat_mean = as.vector(expected),
                         direct_mean = as.vector(manual), archived_mean = as.vector(original))
    list(check = data.frame(panel = panel, cells = length(types), groups = length(spec$types),
                            values = length(actual), max_abs_error = delta, max_abs_direct = independent,
                            max_abs_archived = old.error),
         report = report)
}

stopifnot(identical(dim(obj[["RNA"]]), c(34008L, 22809L)),
          as.character(obj@version) == "4.1.3", !any(panels$D$clusters %in% panels$E$clusters))
checks <- lapply(names(panels), compare)
report <- do.call(rbind, lapply(checks, "[[", "report"))
summary <- do.call(rbind, lapply(checks, "[[", "check"))
stopifnot(nrow(report) == 81L, all(summary$cells == c(4223L, 2449L)))
write.tsv(report, file.path(dest, "heart-means.tsv"))
write.tsv(summary, file.path(dest, "heart-checks.tsv"))
print(summary)
