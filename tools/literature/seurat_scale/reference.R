# SPDX-License-Identifier: GPL-3.0-or-later
# Generate original ScaleData controls in a new, private directory.
suppressPackageStartupMessages(library(Seurat))
stopifnot(packageVersion("Seurat") == "5.6.0", packageVersion("SeuratObject") == "5.4.0")
options(digits = 17, mc.cores = 1)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1, !file.exists(args[1]), dir.create(args[1]))
setwd(args[1])

tab <- function(x, file) {
  write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, eol = "\n")
}
write_layer <- function(m, file) {
  tab(data.frame(cell = colnames(m), t(as.matrix(m)), check.names = FALSE), file)
}

# Input contains all genes for normalization, selected features are supplied in a different order.
case <- function(name, input, metadata, features, regress = character(), factors = character(),
                 split = FALSE, center = TRUE, scale = TRUE, cap = 10, umi = FALSE,
                 normalize = FALSE, sparse = FALSE) {
  stopifnot(dir.create(name), identical(colnames(input), rownames(metadata)))
  if (sparse) {
    Matrix::writeMM(as(input, "dgCMatrix"), file.path(name, "input.mtx"))
    writeLines(rownames(input), file.path(name, "genes"))
    writeLines(colnames(input), file.path(name, "cells"))
  } else write_layer(input, file.path(name, "expression.tsv"))
  tab(data.frame(gene = features), file.path(name, "features.tsv"))
  tab(data.frame(cell = rownames(metadata), metadata)[rev(seq_len(nrow(metadata))), ],
      file.path(name, "metadata.tsv"))
  flags <- c(if (sparse) c("--matrix","input.mtx","--genes","genes","--cells","cells")
             else c("--expression","expression.tsv"),
             "--features","features.tsv", "--normalize",if (normalize) "log" else "none",
             "--center",tolower(center),"--scale",tolower(scale),"--scale-max",as.character(cap),
             "--use-umi",tolower(umi))
  if (length(regress) || split) flags <- c(flags,"--metadata","metadata.tsv")
  if (length(regress)) flags <- c(flags,"--regress",paste(regress,collapse=","))
  if (length(factors)) flags <- c(flags,"--factors",paste(factors,collapse=","))
  if (split) flags <- c(flags,"--split-by","donor")
  writeLines(flags,file.path(name,"flags"))
  normalized <- if (normalize) NormalizeData(as(input, "dgCMatrix"),
                                              scale.factor = 10000, verbose = FALSE) else input
  fit <- function(ids, do.center, do.scale, maximum) {
    latent <- if (length(regress)) droplevels(metadata[ids, regress, drop = FALSE]) else NULL
    ScaleData(object = as.matrix(normalized[,ids,drop=FALSE]), features = features,
              vars.to.regress = if (length(regress)) regress else NULL, latent.data = latent,
              model.use = "linear", use.umi = umi, do.center = do.center, do.scale = do.scale,
              scale.max = maximum, verbose = FALSE)
  }
  groups <- if (split) split.default(colnames(input), metadata$donor) else list(colnames(input))
  # Preserve true cell identities when groups are interleaved.
  reference <- function(center, scale, cap) {
    combined <- do.call(cbind, unname(lapply(groups, fit, center, scale, cap)))
    combined[, colnames(input), drop = FALSE]
  }
  y <- reference(center, scale, cap)
  z <- reference(FALSE, FALSE, Inf)
  stopifnot(identical(rownames(y),features), all(is.finite(y)), all(is.finite(z)))
  write_layer(y,file.path(name,"expected.tsv"))
  write_layer(z,file.path(name,"residuals.tsv"))
}

set.seed(44764)
n <- 132
cell <- sprintf("cell%03d",seq_len(n))
a <- matrix(rpois(37*n,lambda = 3), ncol = n, dimnames = list(paste0("G",1:37),cell))
a[2,] <- 0
a[4,1] <- 501
meta <- data.frame(S.Score = rnorm(n), G2M.Score = rnorm(n), percent.mt = runif(n)*14,
                   nCount_RNA = colSums(a), batch = factor(rep(c("B","C","A"),length.out=n)),
                   donor = rep(c("d2","d1","d3","d4"),length.out=n), row.names = cell)
meta$twice <- 2*meta$S.Score
genes <- rev(rownames(a)[1:31])
cycle <- c("S.Score","G2M.Score")
technical <- c(cycle,"percent.mt","nCount_RNA")
case("raw-scale",a,meta,genes)
case("cycle",a,meta,genes,cycle,normalize=TRUE)
case("technical",a,meta,genes,technical,normalize=TRUE,sparse=TRUE)
case("split",a,meta,genes,c(technical,"batch"),"batch",split=TRUE,normalize=TRUE,cap=1.4)
case("shift",a,meta,genes,technical,umi=TRUE,sparse=TRUE)
case("aliased",a,meta,genes,c(cycle,"twice"),center=FALSE,cap=Inf)
case("center-only",a,meta,genes,cycle,scale=FALSE,cap=Inf)
case("rms",a,meta,genes,center=FALSE,cap=1.75)

data("pbmc_small", package="SeuratObject")
counts <- as.matrix(LayerData(pbmc_small[["RNA"]], layer="counts"))
meta <- data.frame(nCount_RNA=colSums(counts), nFeature_RNA=colSums(counts>0),
                   batch=factor(pbmc_small$groups),row.names=colnames(counts))
case("pbmc",counts,meta,rev(rownames(counts)),c("nCount_RNA","nFeature_RNA","batch"),
     "batch",normalize=TRUE,sparse=TRUE)

# Connect the two native commands using synthetic signatures. No phase labels
# or biological associations are inferred for an actual study.
set.seed(362)
m <- matrix(rpois(150*84, 2.7), 150, 84,
            dimnames=list(sprintf("synthetic%03d", 1:150), sprintf("obs%03d",1:84)))
s <- rownames(m)[1:8]
g2 <- rownames(m)[9:16]
obj <- CreateSeuratObject(m)
obj <- NormalizeData(obj, verbose=FALSE)
expr <- as.matrix(LayerData(obj[["RNA"]], layer="data"))
obj <- CellCycleScoring(obj, s.features=s, g2m.features=g2, ctrl=8,
                        nbin=6, seed=1, set.ident=FALSE)
phases <- obj[[]][,c("S.Score","G2M.Score","Phase")]
obj <- ScaleData(obj, features=rownames(m), vars.to.regress=c("S.Score","G2M.Score"),
                 model.use="linear", verbose=FALSE)
stopifnot(dir.create("score-to-scale"))
tab(data.frame(gene=rownames(expr),expr,check.names=FALSE),"score-to-scale/genes.tsv")
tab(data.frame(module=rep(c("S","G2M"),each=8),gene=c(s,g2)),"score-to-scale/phases.tsv")
tab(data.frame(cell=rownames(phases),phases),"score-to-scale/scores.tsv")
write_layer(expr,"score-to-scale/expression.tsv")
write_layer(LayerData(obj[["RNA"]],layer="scale.data"),"score-to-scale/expected.tsv")

writeLines(capture.output(sessionInfo()),"session.txt")
