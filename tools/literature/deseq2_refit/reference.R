# SPDX-License-Identifier: GPL-3.0-or-later
# Reference output from the original DESeq2 workflow on explicit matrix designs.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 1L) stop("Usage: Rscript --vanilla reference.R NEW_DIR")
suppressPackageStartupMessages(library(DESeq2))
if (packageVersion("DESeq2") != "1.52.0") stop("Use DESeq2 1.52.0 for this comparison")
root <- args[[1L]]
if (!dir.create(root, recursive=FALSE)) stop("Choose a new directory with an existing parent")
options(digits=17, scipen=15, OutDec=".")

write.tsv <- function(tab, file) {
  for (i in seq_along(tab)) {
    if (is.numeric(tab[[i]]))
      tab[[i]] <- ifelse(is.na(tab[[i]]), "NA", sprintf("%.17g", tab[[i]]))
  }
  write.table(tab, file, sep="\t", quote=FALSE, row.names=FALSE, na="NA", fileEncoding="UTF-8")
}

one <- function(tag, inputs, trend="parametric", minimum=7L, filtering=TRUE,
                cooks=TRUE, alpha=.1, minmu=.5, lrt=FALSE, contrast=FALSE) {
  y <- inputs$y
  group <- inputs$group
  norm <- inputs$norm
  X <- if (contrast) cbind(untreated=1-group, treated=group) else cbind(Intercept=1, treated=group)
  rownames(X) <- colnames(y)
  d <- file.path(root, tag)
  stopifnot(dir.create(d), !anyDuplicated(rownames(y)), !anyDuplicated(colnames(y)),
            length(group) == ncol(y), !anyNA(group), !lrt || !contrast)
  put <- function(tab, name) write.tsv(tab, file.path(d, paste0(name, ".tsv")))
  by.gene <- function(x) data.frame(gene=rownames(y), x, check.names=FALSE)
  by.sample <- function(x) data.frame(sample=colnames(y), x, check.names=FALSE)
  put(by.gene(y), "counts")
  put(by.sample(X), "design")
  dds <- DESeqDataSetFromMatrix(y, data.frame(row.names=colnames(y)), design=X)
  if (is.matrix(norm)) {
    normalizationFactors(dds) <- norm
    put(by.gene(norm), "normalization-factors")
  } else {
    sizeFactors(dds) <- norm
    put(by.sample(data.frame(sizeFactor=norm)), "size-factors")
  }

  if (lrt) {
    reduced <- X[, "Intercept", drop=FALSE]
    put(by.sample(reduced), "reduced")
    dds <- DESeq(dds, test="LRT", full=X, reduced=reduced, fitType=trend,
                 minReplicatesForReplace=minimum, minmu=minmu, quiet=TRUE)
  } else {
    dds <- DESeq(dds, test="Wald", full=X, fitType=trend,
                 minReplicatesForReplace=minimum, minmu=minmu, quiet=TRUE)
  }
  coefficient <- if (contrast) NA_character_ else "treated"
  if (contrast) {
    weights <- c(-1, 1)
    put(data.frame(coefficient=colnames(X), weight=weights), "contrast")
    res <- results(dds, contrast=weights, independentFiltering=filtering, cooksCutoff=cooks, alpha=alpha)
  } else {
    res <- results(dds, name=coefficient, independentFiltering=filtering, cooksCutoff=cooks, alpha=alpha)
  }
  put(data.frame(coefficient, trend, filtering, cooks, minmu, alpha, minimum), "settings")
  stopifnot(identical(rownames(res), rownames(y)), all(counts(dds) == y))
  put(by.gene(as.data.frame(res)[, c("baseMean","log2FoldChange","lfcSE","stat","pvalue","padj")]),
      "expected")
  meta <- mcols(dds)
  flags <- if ("replace" %in% names(meta)) meta$replace else rep(NA, nrow(y))
  stopifnot(length(meta$betaIter) == nrow(y), length(meta$maxCooks) == nrow(y),
            length(meta$deviance) == nrow(y))
  put(data.frame(gene=rownames(y), dispersion=dispersions(dds), maxCooks=meta$maxCooks,
                 replace=flags, deviance=meta$deviance, iterations=meta$betaIter), "diagnostics")
  original <- assays(dds)[["cooks"]]
  replaced <- if ("replaceCounts" %in% assayNames(dds)) assays(dds)[["replaceCounts"]] else y
  put(by.gene(original), "cooks")
  put(by.gene(replaced), "replacement-counts")

  # Check the fitted means against the counts used to refit, preserving the
  # original counts and distances as independent diagnostics.
  normalized <- if (is.matrix(norm)) replaced / norm else sweep(replaced, 2, norm, "/")
  stopifnot(isTRUE(all.equal(meta$baseMean, rowMeans(normalized), check.attributes=FALSE,
                             tolerance=1e-10)))
  if (tag == "zeroonly") {
    # No nonempty gene is refitted. The original maxima and iterations survive.
    z <- match("newZero", rownames(y))
    stopifnot(sum(flags, na.rm=TRUE) == 1, flags[z], res$pvalue[z] == 1,
              meta$baseMean[z] == 0, is.finite(meta$betaIter[z]),
              meta$maxCooks[z] > qf(.99, ncol(X), nrow(X) - ncol(X)))
  } else if (tag == "noflags") {
    stopifnot(!any(flags, na.rm=TRUE), all(replaced == y))
  } else if (tag != "pasilla") {
    strong <- match("strong", rownames(y))
    zero <- match("newZero", rownames(y))
    empty <- match("empty", rownames(y))
    cutoff <- qf(.99, ncol(X), nrow(X) - ncol(X))
    stopifnot(original[strong, 1] > cutoff, original[zero, 1] > cutoff,
              is.na(res$pvalue[empty]), is.na(res$log2FoldChange[empty]))
    if (minimum > max(table(group))) {
      stopifnot(!("replace" %in% names(meta)), all(replaced == y), is.na(res$pvalue[strong]))
    } else {
      # The implanted spike would shift this constant-expression row by
      # several log2 units. Its refitted effect should be close to zero.
      stopifnot(flags[strong], replaced[strong, 1] != y[strong, 1],
                is.finite(meta$betaIter[strong]), is.finite(res$pvalue[strong]),
                abs(res$log2FoldChange[strong]) < 1,
                flags[zero], all(replaced[zero, ] == 0), res$baseMean[zero] == 0,
                res$log2FoldChange[zero] == 0, res$lfcSE[zero] == 0,
                res$stat[zero] == 0, res$pvalue[zero] == 1)
      if (sum(group == 1) < minimum) {
        # An outlier in the smaller cell triggers the row refit but is ineligible
        # for count replacement. Disabling results() masking keeps its P value.
        small <- match("ineligible", rownames(y))
        stopifnot(flags[small], original[small, ncol(y)] > cutoff,
                  all(replaced[small, ] == y[small, ]), meta$maxCooks[small] > cutoff,
                  is.na(res$pvalue[small]) == cooks)
      } else stopifnot(all(is.na(meta$maxCooks)))
    }
  }
  cat(tag, "genes", nrow(y), "samples", ncol(y), "actual trend",
      attr(dispersionFunction(dds), "fitType"), "flagged", sum(flags, na.rm=TRUE),
      "changed cells", sum(replaced != y), "newly zero", sum(flags & meta$allZero, na.rm=TRUE), "\n")
}

simulate.panel <- function(n.treated, matrix.norm=FALSE) {
  group <- rep(0:1, times=c(7L, n.treated))
  n <- length(group)
  g <- 320L
  ids <- list(paste0("gene", seq_len(g)), paste0("s", seq_len(n)))
  ids[[1L]][1:4] <- c("empty", "strong", "newZero", "ineligible")
  sf <- exp(rnorm(n, sd=.14))
  offset <- matrix(rep(sf, each=g), g, n, dimnames=ids)
  if (matrix.norm) offset <- offset * matrix(exp(rnorm(g*n, sd=.1)), g, n)
  baseline <- 2^runif(g, 3, 10)
  effect <- rep(c(0, 1, 0, -1, 2, -2), length.out=g)
  dispersion <- (.08 + 2 / baseline) * exp(rnorm(g, sd=.3))
  mu <- baseline * offset * 2^outer(effect, group)
  y <- matrix(rnbinom(g*n, mu=mu, size=1/dispersion), g, n, dimnames=ids)
  y[1, ] <- 0L
  y[2, ] <- round(24 * offset[2, ])
  y[2, 1] <- 4000L
  y[3, ] <- 0L
  y[3, 1] <- 3000L
  y[4, ] <- round(18 * offset[4, ])
  y[4, n] <- 3200L
  storage.mode(y) <- "integer"
  list(y=y, group=group, norm=if (matrix.norm) offset else sf)
}

set.seed(152007, kind="Mersenne-Twister", normal.kind="Inversion", sample.kind="Rejection")
balanced <- simulate.panel(7L)
mixed <- simulate.panel(4L, matrix.norm=TRUE)
one("all", balanced)
one("mixed", mixed, trend="local")
one("lrt", balanced, lrt=TRUE, trend="mean", filtering=FALSE)
one("contrast", balanced, contrast=TRUE, alpha=.05)
one("none", balanced, minimum=8L)
one("nomask", mixed, trend="local", cooks=FALSE)
one("minmu", balanced, minmu=1e-6)

# All measured genes in the seven fly libraries packaged by Bioconductor.
ext <- system.file("extdata", package="DESeq2")
if (!nzchar(ext)) stop("Restore the DESeq2 extdata files to run the measured control")
counts.file <- file.path(ext, "pasilla_gene_counts.tsv.gz")
annotation.file <- file.path(ext, "pasilla_sample_annotation.csv")
y <- as.matrix(read.delim(counts.file, row.names="gene_id", check.names=FALSE))
annotation <- read.csv(annotation.file, row.names=1)
rownames(annotation) <- sub("fb$", "", rownames(annotation))
stopifnot(setequal(rownames(annotation), colnames(y)))
condition <- as.character(annotation[colnames(y), "condition"])
stopifnot(sum(condition == "untreated") == 4L, sum(condition == "treated") == 3L, ncol(y) == 7L)
cat("pasilla bundled by DESeq2", as.character(packageVersion("DESeq2")), "source MD5",
    unname(tools::md5sum(c(counts.file, annotation.file))), "\n")
one("pasilla", list(y=y, group=as.integer(condition == "treated"),
                    norm=estimateSizeFactorsForMatrix(y)), minimum=3L)

# Eligible design cells with no nonempty rows to refit.
edge <- balanced
edge$y[c(2,4), ] <- edge$y[c(5,6), ]
one("zeroonly", edge)
edge$y[3, ] <- edge$y[7, ]
one("noflags", edge)
