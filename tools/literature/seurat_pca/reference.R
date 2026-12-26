# SPDX-License-Identifier: GPL-3.0-or-later
# Independent controls for the variance-weighted forward Seurat PCA.
# The Python harness pins the source file before handing it to R.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3, !file.exists(args[3]), dir.create(args[3]))
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat") == "5.6.0", packageVersion("SeuratObject") == "5.4.0",
          packageVersion("irlba") == "2.4.1")
options(digits = 17, OutDec = ".", mc.cores = 1)
ns <- new.env(parent = asNamespace("Seurat"))
methods <- c("PrepDR", "RunPCA.default")
for (e in parse(args[1], keep.source = FALSE)) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.symbol(e[[2]]) &&
      as.character(e[[2]]) %in% methods) eval(e, envir = ns)
}
stopifnot(setequal(ls(ns), methods))
# SeuratObject 5.4 removed the old slot argument. Map the older argument name
# at the accessor boundary, leaving both v5.1.0 function bodies unchanged.
ns$GetAssayData <- function(object, slot) SeuratObject::GetAssayData(object, layer = slot)
write.matrix <- function(x, path, key) {
  stopifnot(all(is.finite(x)))
  df <- data.frame(id = rownames(x), x, check.names = FALSE)
  names(df)[1] <- key
  write.table(df, path, row.names = FALSE, quote = FALSE, sep = "\t")
}
run <- function(x, id, features, k) {
  d <- file.path(args[3], id)
  stopifnot(dir.create(d))
  write.matrix(t(x), file.path(d, "scaled.tsv"), "cell")
  writeLines(c("feature", features), file.path(d, "features.tsv"))
  assay <- CreateAssayObject(data = x)
  LayerData(assay, layer = "scale.data") <- x
  z <- ns$PrepDR(object = assay, features = features, verbose = TRUE)
  for (mode in c("exact", "uncentered")) {
    dest <- file.path(d, mode)
    stopifnot(dir.create(dest))
    centered <- mode == "exact"
    more <- if (centered) list() else list(tol = 1e-11, maxit = 5000)
    fit <- do.call(ns$RunPCA.default, c(list(object = z, assay = "RNA", npcs = k, seed.use = 42,
                    verbose = FALSE, weight.by.var = TRUE, approx = !centered), more))
    s <- Embeddings(fit)
    v <- Loadings(fit)
    sd <- Stdev(fit)[seq_len(k)]
    total <- fit@misc$total.variance
    stopifnot(is.finite(total), identical(rownames(s), colnames(z)), identical(rownames(v), rownames(z)))
    # Independently verify the retained spectrum using R's LAPACK SVD.
    target <- if (centered) scale(t(z), center = TRUE, scale = FALSE) else t(z)
    exact <- svd(target, nu = 0, nv = 0)$d[seq_len(k)] / sqrt(ncol(z) - 1)
    stopifnot(max(abs(exact - sd)) < 1e-8, max(abs(target %*% v - s)) < 1e-7)
    write.matrix(s, file.path(dest, "scores.tsv"), "cell")
    write.matrix(v, file.path(dest, "loadings.tsv"), "feature")
    stats <- cbind(stdev = sd, total_variance = total, variance_ratio = sd^2 / total)
    rownames(stats) <- colnames(s)
    write.matrix(stats, file.path(dest, "variance.tsv"), "component")
    write.matrix(cbind(mean = rowMeans(z), subtracted = if (centered) rowMeans(z) else rep(0, nrow(z))),
                 file.path(dest, "centers.tsv"), "feature")
  }
}

# The 80-cell reduced assay ships with SeuratObject.
pb <- LayerData(pbmc_small[["RNA"]], layer = "scale.data")
run(pb, "pbmc", rev(rownames(pb)), 5L)
set.seed(7821)
x <- matrix(rnorm(96 * 24), nrow = 24, dimnames = list(paste0("G",1:24),paste0("s",1:96)))
x[,1] <- x[,1] + seq_len(24)
x <- ScaleData(x, scale.max = 1.4, verbose = FALSE)
x <- rbind(x, flat = 0)
run(x, "clipped", c("flat", "absent", "G9", rev(rownames(x)[1:24])), 5L)

# Compare from an identical integrated layer, avoiding a confound from anchor discovery.
joint <- read.delim(args[2], row.names = 1, check.names = FALSE)
z <- ScaleData(t(as.matrix(joint)), verbose = FALSE)
run(z, "joint", rownames(z), 5L)
writeLines(capture.output(sessionInfo()), file.path(args[3],"session.txt"))
