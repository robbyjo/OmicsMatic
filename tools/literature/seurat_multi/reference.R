#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent Seurat controls. No Java outputs or precomputed anchors are read.
args <- commandArgs(trailingOnly = TRUE)
sct <- length(args) == 2L && args[2L] == "--sct"
if ((!sct && length(args) != 1L) || file.exists(args[1L]))
  stop("Usage: Rscript --vanilla reference.R NEW_DIR [--sct]")
root <- args[1L]
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat") == "5.6.0",
          packageVersion("SeuratObject") == "5.4.0")
options(Seurat.object.assay.version = "v5", digits = 17, OutDec = ".")
stopifnot(dir.create(root, recursive = FALSE))

fmt <- function(x) {
  stopifnot(all(is.finite(x)))
  sprintf("%.17g", x)
}
flag <- function(x) if (x) "true" else "false"

# Keep the package namespace and registered S3 methods intact. Only copies of
# the call chain consult these bindings. The original run bypasses them all.
instrument <- function(exact, log) {
  ns <- asNamespace("Seurat")
  local.ns <- new.env(parent = ns)
  for (name in c("IntegrateData", "PairwiseIntegrateReference", "RunIntegration", "MapQueryData")) {
    f <- get(name, envir = ns, inherits = FALSE)
    environment(f) <- local.ns
    local.ns[[name]] <- f
  }
  log$pc <- 0L
  log$neighbors <- list()
  if (exact) {
    # The Seurat S3 method forwards approx to RunPCA.default.
    local.ns$RunPCA <- function(...) {
      log$pc <- log$pc + 1L
      Seurat::RunPCA(..., approx = FALSE)
    }
  }
  local.ns$record.search <- function(query, endpoints, index, raw) {
    step <- length(log$neighbors) + 1L
    k <- ncol(index)
    stopifnot(nrow(index) == length(query), identical(dim(raw), dim(index)),
              all(index >= 1 & index <= length(endpoints)), all(is.finite(raw)),
              all(raw[, k] > 0))
    if (exact && any(raw[, -1L, drop = FALSE] <= raw[, -k, drop = FALSE]))
      stop("Tied or unordered exact neighbor distances at step ", step)
    log$neighbors[[step]] <- data.frame(
      step = step, cell = rep(query, each = k), rank = rep(seq_len(k), times = length(query)),
      anchor_query = endpoints[as.vector(t(index))], distance = fmt(as.vector(t(raw))),
      stringsAsFactors = FALSE)
    invisible(NULL)
  }
  f <- get("FindWeights", envir = ns, inherits = FALSE)
  if (exact) {
    stopifnot(identical(formals(f)$nn.method, "annoy"))
    formals(f)$nn.method <- "rann"
  }
  # Observe the original k-NN object at function exit, before locals vanish.
  # The local 'distances' has already been converted to a similarity.
  body(f) <- substitute({
    on.exit({
      if (exists("cell.index", inherits = FALSE))
        record.search(nn.cells2, anchors.cells2, cell.index, Distances(knn_2_2))
    }, add = TRUE)
    ORIGINAL
  }, list(ORIGINAL = body(f)))
  environment(f) <- local.ns
  local.ns$FindWeights <- f
  local.ns$IntegrateData
}

simulate <- function(sizes, seed) {
  set.seed(seed)
  g <- 128L
  n <- sum(sizes)
  y <- matrix(rpois(g * n, runif(g, .3, 5)), nrow = g,
              dimnames = list(paste0("G", seq_len(g)), paste0("C", seq_len(n))))
  batch <- rep(seq_along(sizes), times = sizes)
  for (i in seq_along(sizes)) {
    shifted <- (i - 1L) * 10L + seq_len(10L)
    y[shifted, batch == i] <- y[shifted, batch == i] + 1L
  }
  y
}

reference <- function(tag, y, sizes, seed, dims, l2, sd, requested = NULL, fixed = 0L,
                      reduction = "rpca", kfilter = NA_integer_, alternate = FALSE, maxfeatures = 200L) {
  normalization <- if (sct) "SCT" else "LogNormalize"
  ka <- 5L
  ks <- 10L
  kw <- 8L
  manual <- !is.null(requested)
  preserve <- manual
  genes <- rownames(y)
  n <- length(sizes)
  stopifnot(ncol(y) == sum(sizes), min(sizes) >= 22L,
            !anyDuplicated(colnames(y)), !anyDuplicated(genes),
            !any(grepl("[[:space:]]", c(genes, colnames(y)))))
  groups <- rep(seq_len(n), times = sizes)
  # Avoid a tie in the automatic complete-linkage guide tree by using the
  # first seeded partition with distinct pair similarities. Never edit scores.
  for (attempt in 0:9) {
    if (attempt > 0L && tag == "unequal") y <- simulate(sizes, seed + attempt)
    set.seed(seed + attempt)
    order <- if (tag == "pbmc") sample(seq_len(ncol(y))) else seq_len(ncol(y))
    parts <- split(order, groups)
    objects <- lapply(seq_len(n), function(i) {
      obj <- CreateSeuratObject(counts = y[, parts[[i]], drop = FALSE], project = paste0("D", i))
      stopifnot(inherits(obj[["RNA"]], "Assay5"))
      if (!sct) return(NormalizeData(obj, normalization.method = "LogNormalize", verbose = FALSE))
      # Provide a numeric nuisance covariate for the synthetic controls.
      obj$mitoRatio <- as.numeric(y[1, parts[[i]]]) / colSums(y[, parts[[i]]])
      SCTransform(obj, vst.flavor = "v1", vars.to.regress = "mitoRatio",
                  variable.features.n = 60, return.only.var.genes = FALSE, verbose = FALSE)
    })
    if (sct) {
      layers <- lapply(objects, function(o) LayerData(o, assay = "SCT", layer = "scale.data"))
      available <- Reduce(intersect, lapply(layers, rownames))
      for (layer in layers) {
        available <- available[apply(layer[available, , drop = FALSE], 1L, sd) > 0]
      }
      stopifnot(length(available) > 2 * dims)
      nfeatures <- min(96L, length(available))
      features <- if (alternate) tail(available, nfeatures) else head(available, nfeatures)
      genes <- features
      objects <- PrepSCTIntegration(object.list = objects, anchor.features = features, verbose = FALSE)
      data <- lapply(objects, function(obj) t(as.matrix(LayerData(obj, layer = "scale.data")[genes, ])))
    } else {
      data <- lapply(objects, function(obj) t(as.matrix(LayerData(obj, layer = "data")[genes, ])))
      common <- Reduce("&", lapply(data, function(x) {
        colSums(x > 0) >= 3L & apply(x, 2L, function(v) max(v) > min(v))
      }))
      # Include genes outside the PCA panel in every corrected expression table.
      features <- head(genes[common], 96L)
      stopifnot(length(features) > 2L * dims, length(features) < length(genes))
    }
    if (reduction == "rpca") objects <- lapply(objects, function(obj) {
      if (!sct) obj <- ScaleData(obj, features = features, verbose = FALSE)
      RunPCA(obj, features = features, npcs = dims, approx = FALSE, verbose = FALSE)
    })
    a <- FindIntegrationAnchors(object.list = objects, reduction = reduction,
      normalization.method = normalization, anchor.features = features, dims = seq_len(dims),
      reference = if (fixed) fixed else NULL, k.filter = kfilter, max.features = maxfeatures,
      svd.method = "rspectra",
      k.anchor = ka, k.score = ks, nn.method = "rann", l2.norm = l2, verbose = FALSE)
    pairs <- a@anchors[a@anchors$dataset1 < a@anchors$dataset2, , drop = FALSE]
    stopifnot(nrow(pairs) * 2L == nrow(a@anchors), all(is.finite(pairs$score)),
              all(pairs$score >= 0 & pairs$score <= 1))
    if (manual || fixed) break
    sim <- Seurat:::CountAnchors(a@anchors, a@offsets, sizes)
    pair.scores <- sim[lower.tri(sim)]
    stopifnot(all(pair.scores > 0))
    if (!anyDuplicated(pair.scores)) break
    if (attempt == 9L) stop("Tied automatic guide tree in ", tag)
  }
  ids <- unlist(lapply(data, rownames), use.names = FALSE)
  anchors <- data.frame(cell1 = ids[a@offsets[pairs$dataset1] + pairs$cell1],
                        cell2 = ids[a@offsets[pairs$dataset2] + pairs$cell2],
                        score = fmt(pairs$score))
  stopifnot(!anyNA(anchors), !anyDuplicated(anchors[, 1:2]))
  run <- function(IntegrateData) {
    set.seed(seed)
    integrated <- IntegrateData(anchorset = a, normalization.method = normalization,
      features = features, features.to.integrate = genes, dims = seq_len(dims),
      k.weight = kw, sd.weight = sd, preserve.order = preserve, sample.tree = requested,
      verbose = FALSE)
    x <- LayerData(integrated, assay = "integrated", layer = "data")
    stopifnot(identical(colnames(x), ids), setequal(rownames(x), genes))
    scaled <- if (sct) LayerData(integrated, assay = "integrated", layer = "scale.data") else NULL
    list(value = t(as.matrix(x[genes, ids, drop = FALSE])),
         scaled = if (sct) t(as.matrix(scaled[genes, ids, drop = FALSE])) else NULL,
         tree = if (fixed) cbind(-fixed, -setdiff(seq_len(n), fixed)) else integrated@tools$Integration@sample.tree)
  }
  original <- run(Seurat::IntegrateData)
  observed <- new.env(parent = emptyenv())
  replay <- run(instrument(FALSE, observed))
  stopifnot(identical(original, replay), length(observed$neighbors) == n - 1L)
  controlled <- new.env(parent = emptyenv())
  expected <- run(instrument(TRUE, controlled))
  stopifnot(controlled$pc == n - 1L, length(controlled$neighbors) == n - 1L,
            identical(original$tree, expected$tree))
  if (manual) stopifnot(all(original$tree == requested))
  if (tag == "unequal") {
    initial <- Seurat:::BuildSampleTree(sim)
    stopifnot(any(original$tree != initial))
  }

  folder <- file.path(root, tag)
  stopifnot(dir.create(folder))
  emit <- function(name, tab) {
    write.table(tab, file.path(folder, paste0(name, ".tsv")), sep = "\t", quote = FALSE,
                row.names = FALSE, fileEncoding = "UTF-8")
  }
  expression <- function(name, x) {
    values <- matrix(fmt(x), nrow = nrow(x), dimnames = dimnames(x))
    emit(name, data.frame(cell = rownames(x), values, check.names = FALSE))
  }
  tree <- function(name, x) emit(name, data.frame(left = x[, 1L], right = x[, 2L]))
  files <- paste0("sample", seq_len(n))
  emit("manifest", data.frame(dataset = paste0("D", seq_len(n)), file = paste0(files, ".tsv")))
  for (i in seq_len(n)) expression(files[i], data[[i]])
  emit("features", data.frame(feature = features))
  emit("settings", data.frame(dims = dims, ka = ka, ks = ks, kw = kw, sd = fmt(sd),
       l2 = flag(l2), preserve = flag(preserve), manual = flag(manual),
       fixed = fixed, reduction = reduction, maxfeatures = maxfeatures, kfilter = if (is.na(kfilter)) 0L else kfilter))
  emit("anchors", anchors)
  tree("tree", original$tree)
  if (manual) tree("requested", requested)
  expression("expected", expected$value)
  expression("original", original$value)
  if (sct) {
    expression("expected-scale", expected$scaled)
    expression("original-scale", original$scaled)
  }
  emit("original-neighbors", do.call(rbind, observed$neighbors))
  emit("exact-neighbors", do.call(rbind, controlled$neighbors))
  cat(tag, "partition", seed + attempt, "cells", length(ids), "features", length(features),
      "anchors", nrow(anchors), "max controlled vs original", fmt(max(abs(expected$value - original$value))), "\n")
}

pb <- LayerData(pbmc_small, assay = "RNA", layer = "counts")
if (!sct) {
  reference("pbmc", pb, c(23L, 26L, 31L), 291L, 4L, TRUE, 1)
  sizes <- rep(28L, 4L)
  requested <- rbind(c(-1L, -2L), c(-3L, -4L), c(1L, 2L))
  reference("balanced", simulate(sizes, 1934L), sizes, 1934L, 5L, FALSE, 1.25, requested)
  sizes <- c(23L, 31L, 37L)
  reference("unequal", simulate(sizes, 834L), sizes, 834L, 5L, TRUE, .75)
} else {
  sizes <- c(40L, 47L, 43L)
  y <- simulate(sizes, 831L)
  reference("first", y, sizes, 831L, 5L, TRUE, 1, fixed = 1L, reduction = "cca")
  reference("panel", y, sizes, 831L, 5L, TRUE, 1, fixed = 1L, reduction = "cca",
            kfilter = 14L, alternate = TRUE)
  reference("limited", y, sizes, 831L, 5L, TRUE, 1, fixed = 1L, reduction = "cca",
            kfilter = 14L, alternate = TRUE, maxfeatures = 42L)
  reference("second", y, sizes, 831L, 5L, FALSE, 1.2, fixed = 2L)
  reference("pbmc", pb, c(23L, 26L, 31L), 291L, 4L, TRUE, 1)
  sizes <- rep(32L, 4L)
  requested <- rbind(c(-1L, -2L), c(-3L, -4L), c(1L, 2L))
  reference("balanced", simulate(sizes, 1934L), sizes, 1934L, 5L, TRUE, 1.25, requested)
}
