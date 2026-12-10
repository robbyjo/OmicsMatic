# SPDX-License-Identifier: GPL-3.0-or-later
# Verify the packaged comparison with an independent call to the upstream function.
a <- commandArgs(trailingOnly = TRUE)
stopifnot(length(a) == 3L, a[1] %in% c("inputs", "direct", "check"))
mode <- a[1]
dir <- normalizePath(a[2], mustWork=TRUE)
case <- match.arg(a[3], c("pbmc", "weighted", "rank-limit", "one-type"))
stopifnot(as.character(packageVersion("scDist")) == "1.1.5")
txt <- function(x, name) write.table(x, file.path(dir, name), sep="\t", quote=FALSE, row.names=FALSE)
options(digits=17, contrasts=c("contr.treatment", "contr.poly"))
if (mode == "inputs") {
  data("pbmc_small", package="SeuratObject", envir=environment())
  x <- as.matrix(SeuratObject::GetAssayData(pbmc_small, assay="RNA", layer="data"))
  group <- pbmc_small[[]][colnames(x), "groups"]
  types <- paste0("type-", as.character(SeuratObject::Idents(pbmc_small)[colnames(x)]))
  stopifnot(nrow(x) == 230, ncol(x) == 80, length(unique(group)) == 2L)
  if (case == "rank-limit") x <- x[seq_len(12), , drop=FALSE]
  if (case == "one-type") types[] <- "only"
  cells <- data.frame(cell=colnames(x), group=as.character(group), class=types)
  w <- if (case == "weighted") (seq_len(nrow(x)) %% 7)/5 else NULL
  txt(data.frame(gene=rownames(x), x, check.names=FALSE), "expression.tsv")
  txt(cells[rev(seq_len(nrow(cells))), , drop=FALSE], "metadata.tsv")
  if (!is.null(w)) txt(data.frame(gene=rev(rownames(x)), weight=rev(w)), "weights.tsv")
} else if (mode == "direct") {
  x <- as.matrix(read.delim(file.path(dir,"expression.tsv"), check.names=FALSE, row.names=1))
  meta <- read.delim(file.path(dir,"metadata.tsv"), stringsAsFactors=FALSE)
  meta <- meta[match(colnames(x),meta$cell), , drop=FALSE]
  metadata <- data.frame(original_group=factor(meta$group), type=meta$class, row.names=meta$cell)
  w <- if (case == "weighted") (seq_len(nrow(x)) %% 7)/5 else NULL
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  requireNamespace("scDist", quietly=TRUE)
  requireNamespace("tidyverse", quietly=TRUE)
  set.seed(641L)
  f <- getFromNamespace("condition_v_celltype_distance", "scDist")
  r <- f(x, metadata, fixed.effects="original_group", clusters="type",
         d=if (case == "rank-limit") 2L else 3L, min.count.per.cell=6L, weights=w)
  saveRDS(r, file.path(dir, "direct.rds"))
} else {
  d <- readRDS(file.path(dir, "direct.rds"))
  target <- file.path(dir, "packaged")
  z <- readRDS(file.path(target, "comparison.rds"))
  stopifnot(identical(d$D, z$D), identical(d$plot$data, z$plot$data),
            identical(d$plot$layers[[3L]]$data, z$plot$layers[[3L]]$data))
  read_tsv <- function(name) read.delim(file.path(target, name), check.names=FALSE, colClasses="character")
  m <- read_tsv("cell-type-distances.tsv")
  e <- read_tsv("condition-distances.tsv")
  state <- read_tsv("comparison-status.tsv")
  n <- nrow(d$D)
  ids <- rownames(d$D)
  if (is.null(ids)) ids <- as.character(seq_len(n))
  ix <- cbind(match(m$cluster_a, ids), match(m$cluster_b, ids))
  stopifnot(nrow(m) == n^2, !anyNA(ix), !anyDuplicated(m[c("cluster_a","cluster_b")]),
            identical(as.numeric(m$distance), as.numeric(d$D[ix])))
  point <- tail(d$plot$layers[[3L]]$data, n)
  stopifnot(identical(e$cluster, ids), identical(as.numeric(e$distance), as.numeric(point$value)),
            identical(e$source_plot_label, as.character(point$Var1)))
  stopifnot(nrow(state) == choose(n,2))
  pairs <- as.numeric(state$distance)
  stopifnot(identical(pairs, as.numeric(d$D[lower.tri(d$D)])))
  expected <- ifelse(!is.finite(pairs),"nonfinite_source_fit",
                     ifelse(pairs == 0,"zero_or_failed_source_fit","estimated"))
  stopifnot(identical(as.character(state$status), as.character(expected)))
  if (case == "rank-limit") {
    stopifnot(n > 1, all(pairs == 0),
              any(grepl("caught pairwise fit error", readLines(file.path(target,"WARNINGS.md")), fixed=TRUE)))
  }
  if (case %in% c("pbmc","weighted")) stopifnot(length(pairs) > 0, any(pairs > 0))
  txt(data.frame(case=case, cells=80, genes=if (case == "rank-limit") 12L else 230L,
                 types=n, matrix_values=nrow(m), condition_distances=nrow(e), distinct_pairs=nrow(state),
                 source_zero_pairs=sum(pairs == 0), original_matrix_identical=TRUE,
                 original_plot_data_identical=TRUE), "verified.tsv")
}
