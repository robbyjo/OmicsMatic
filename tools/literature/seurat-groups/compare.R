#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Use Rscript --vanilla compare.R JAVA JAR GSE213796_RAW.tar NEW
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4)
java <- normalizePath(args[1], mustWork = TRUE)
jar <- normalizePath(args[2], mustWork = TRUE)
archive <- normalizePath(args[3], mustWork = TRUE)
dir <- args[4]
if (file.exists(dir) || !dir.create(dir)) stop("Choose a new validation directory")
suppressPackageStartupMessages(library(Seurat))
stopifnot(as.character(packageVersion("Seurat")) == "5.6.0")
options(digits = 17, stringsAsFactors = FALSE)

write.table0 <- function(data, file) {
  write.table(data, file, row.names = FALSE, quote = FALSE, sep = "\t")
}
read.table0 <- function(file) {
  read.delim(file, row.names = NULL, check.names = FALSE, quote = "\"", comment.char = "")
}
run <- function(tag, operation, input, metadata, group, ...) {
  path <- file.path(dir, tag)
  argv <- c("-Xmx1g", "-jar", shQuote(jar), "seurat-groups", operation,
            "--matrix", shQuote(input), "--cells", shQuote(metadata),
            "--group-by", group, ..., "--out", shQuote(path), "--no-config", "--no-log")
  stopifnot(system2(java, argv) == 0)
  path
}
delta <- function(x, expected) {
  stopifnot(length(x) == length(expected), identical(is.na(as.vector(x)), is.na(as.vector(expected))))
  d <- max(c(0, abs(x - expected)), na.rm = TRUE)
  stopifnot(is.finite(d), d < 1e-10)
  d
}
reports <- list()
report <- function(tag, x, err) {
  reports[[tag]] <<- data.frame(test = tag, values = length(x), max_abs_error = err)
}
dot.check <- function(tag, obj, features, input, meta, field, settings, extra) {
  ref <- do.call(Seurat::DotPlot, c(list(object = obj, features = features,
                                      group.by = field, assay = "RNA"), settings))$data
  path <- run(tag, "dotplot", input, meta, field, extra)
  dots <- read.table0(file.path(path, "dots.tsv"))
  obs <- paste(dots$group, dots$gene, sep = "\t")
  expected <- paste(ref$id, ref$features.plot, sep = "\t")
  stopifnot(!anyDuplicated(obs), !anyDuplicated(expected), setequal(obs, expected),
            identical(unique(dots$gene), features),
            identical(unique(dots$group), levels(ref$id)))
  ref <- ref[match(obs, expected), , drop = FALSE]
  for (name in c("avg.exp", "pct.exp", "avg.exp.scaled")) {
    report(paste(tag, name, sep = "."), ref[[name]], delta(dots[[name]], ref[[name]]))
  }
  stopifnot(file.exists(file.path(path, "dotplot.svg")))
}
dense <- function(x, name) {
  path <- file.path(dir, name)
  m <- as.matrix(x)
  write.table0(data.frame(gene = rownames(m), matrix(sprintf("%.17g", m), nrow(m),
                  dimnames = dimnames(m)), check.names = FALSE), path)
  path
}

# Package example. Factor order deliberately differs from sorted order.
data("pbmc_small", package = "SeuratObject")
obj <- pbmc_small
obj$source <- factor(rep(c("3", "1", "2", "1"), length.out = ncol(obj)), levels = c("3", "2", "1"))
obj$lineage <- factor(rep(c("B_cell", "T_cell", "T_cell", "B_cell"), length.out = ncol(obj)),
                      levels = c("T_cell", "B_cell"))
obj$one <- "common"
meta <- file.path(dir, "annotations.tsv")
lev <- file.path(dir, "levels.tsv")
write.table0(data.frame(cell = colnames(obj), source = obj$source, lineage = obj$lineage, one = obj$one), meta)
write.table0(data.frame(field = c(rep("source",3), rep("lineage",2)),
                        level = c(levels(obj$source),levels(obj$lineage))), lev)
counts <- LayerData(obj, assay = "RNA", layer = "counts")
mm <- file.path(dir, "counts.mtx")
genes <- file.path(dir, "genes.tsv")
invisible(Matrix::writeMM(counts, mm))
write.table0(data.frame(gene = rownames(counts)), genes)
group <- c("source","lineage")
norm <- dense(LayerData(obj, assay = "RNA", layer = "data"), "data.tsv")
for (tag in c("aggregate", "data", "counts", "scale.data", "single")) {
  aggregate <- tag %in% c("aggregate","single")
  keys <- if (tag == "single") "one" else group
  original <- if (aggregate) {
    AggregateExpression(obj, group.by = keys, assays = "RNA", verbose = FALSE)$RNA
  } else {
    AverageExpression(obj, group.by = keys, assays = "RNA", layer = tag, verbose = FALSE)$RNA
  }
  m <- if (aggregate || tag == "counts") mm else if (tag == "data") norm else
       dense(LayerData(obj, assay = "RNA", layer = tag), "scale.tsv")
  path <- run(tag, if (aggregate) "aggregate" else "average", m, meta, paste(keys,collapse=","),
              if (m == mm) c("--genes",shQuote(genes)), if (!aggregate) c("--layer",tag),
              if (tag != "single") c("--levels",shQuote(lev)))
  actual <- read.table0(file.path(path, if (aggregate) "counts.tsv" else "averages.tsv"))
  stopifnot(identical(actual$gene,rownames(original)),identical(names(actual)[-1],colnames(original)))
  report(tag, as.matrix(original), delta(as.matrix(actual[,-1,drop=FALSE]),as.matrix(original)))
}
features <- rownames(counts)[c(8, 1, 3, 22, 25, 75)]
targets <- file.path(dir, "targets.tsv")
write.table0(data.frame(gene = features), targets)
write.table0(data.frame(field="lineage", level=levels(obj$lineage)), lev)
# When thresholding creates NA, Seurat 5.6.0 fails during subsequent size clipping.
bad <- tryCatch(DotPlot(obj, features = features, group.by = "lineage", dot.min = 0.1,
                        scale.min = 20, scale.max = 80), error = function(e) conditionMessage(e))
stopifnot(is.character(bad), grepl("missing values are not allowed", bad, fixed = TRUE))
dot.check("scaled", obj, features, norm, meta, "lineage",
          list(dot.min = 0.1, col.min = -0.35, col.max = 0.45),
          c("--levels",shQuote(lev), "--features",shQuote(targets), "--dot-min","0.1",
            "--col-min","-0.35","--col-max","0.45"))
dot.check("bounded", obj, features, norm, meta, "lineage",
          list(scale.min=20,scale.max=80), c("--levels",shQuote(lev), "--features",shQuote(targets),
            "--scale-min","20","--scale-max","80"))
dot.check("unscaled", obj, features, norm, meta, "one", list(scale = FALSE,scale.by = "size"),
          c("--features",shQuote(targets), "--scale","false","--scale-by","size"))

# P200 stage comparison. These source counts contain no published cell-type assignments.
files <- c("GSM6594421_Fetal_75","GSM6594422_Fetal_92","GSM6594423_Adult")
stages <- c("Fetal week 7.5","Fetal week 9.2","Adult")
genes <- c("EYA4","EYA1","CYP26A1","CYP26C1","LMO4")
extracted <- file.path(dir, "GSE213796")
stopifnot(dir.create(extracted))
entries <- as.vector(outer(files, c("_barcodes.tsv.gz","_features.tsv.gz","_matrix.mtx.gz"), paste0))
stopifnot(setequal(untar(archive, list=TRUE, tar="internal"), entries))
untar(archive, files=entries, exdir=extracted, tar="internal")
read.stage <- function(prefix) {
  base <- file.path(extracted,prefix)
  ids <- read.delim(paste0(base,"_features.tsv.gz"),header=FALSE)
  labels <- readLines(paste0(base,"_barcodes.tsv.gz"))
  x <- as(Matrix::readMM(paste0(base,"_matrix.mtx.gz")), "CsparseMatrix")
  stopifnot(nrow(x) == nrow(ids), ncol(x) == length(labels), !anyDuplicated(labels),
            all(table(factor(ids[[2]],levels=genes)) == 1L), all(Matrix::colSums(x)>0))
  colnames(x) <- paste0(prefix,"-",labels)
  # Retain the complete feature pool through normalization.
  z <- NormalizeData(x, normalization.method = "LogNormalize", scale.factor = 10000, verbose = FALSE)
  pos <- match(genes,ids[[2]])
  list(counts = x[pos, , drop=FALSE], data = z[pos, , drop=FALSE])
}
samples <- lapply(files, read.stage)
join <- function(slot) {
  x <- do.call(cbind,lapply(samples, "[[", slot))
  rownames(x) <- genes
  x
}
x <- join("counts")
z <- join("data")
stopifnot(ncol(x) == 23792)
ear <- CreateSeuratObject(counts=x, assay="RNA")
LayerData(ear, assay="RNA", layer="data") <- z
ear$stage <- factor(rep(stages, times=vapply(samples,function(a)ncol(a$data),integer(1))), levels=stages)
meta <- file.path(dir, "ear-meta.tsv")
lev <- file.path(dir, "ear-levels.tsv")
write.table0(data.frame(cell=colnames(ear),stage=ear$stage), meta)
write.table0(data.frame(field="stage",level=stages),lev)
dot.check("ear", ear, genes, dense(z, "ear-data.tsv"), meta, "stage", list(), c("--levels",shQuote(lev)))
write.table0(do.call(rbind,reports),file.path(dir,"checks.tsv"))
writeLines(capture.output(sessionInfo()),file.path(dir,"session.txt"))
print(do.call(rbind,reports))
