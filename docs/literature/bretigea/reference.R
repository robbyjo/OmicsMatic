# SPDX-License-Identifier: GPL-3.0-or-later
# Run in verify.py's fresh scratch directory. The package code and both data
# objects come from the pinned CRAN mirror archive, not the Java implementation.
options(digits = 17)
source("findCells.R")
x <- get(load("aba_marker_expression.rda"))
m <- get(load("markers_df_human_brain.rda"))
stopifnot(identical(dim(x), c(395L, 377L)), nrow(m) == 5500L,
          identical(unique(m$cell), c("ast", "end", "mic", "neu", "oli", "opc")))
tsv <- function(data, file)
    write.table(data, file, sep = "\t", row.names = FALSE, quote = FALSE)
tsv(data.frame(gene = rownames(x), x), "expression.tsv")
tsv(m, "markers.tsv")
# R015 supplies expression PCs separately. Use PCs of the fixture here only.
pc <- prcomp(t(x), rank. = 10)$x
tsv(data.frame(sample = rownames(pc), pc)[nrow(pc):1, ], "pcs.tsv")
for (method in c("SVD", "PCA")) {
    run <- function(center) findCells(x, m, nMarker = 50, method = method, scale = center)
    z <- run(TRUE)
    u <- run(FALSE)
    colnames(u) <- paste0(colnames(u), "_unscaled")
    scores <- cbind(z, u)
    tsv(data.frame(sample = rownames(scores), scores), paste0(method, ".tsv"))
    tsv(data.frame(score = colnames(scores), cor(scores, pc)), paste0(method, "-cor.tsv"))
}
keep <- lapply(split(m$markers, m$cell), function(genes)
    head(genes[genes %in% rownames(x)[rowSums(x > 0) > 0]], 50))
tsv(stack(keep), "selected.tsv")
writeLines(R.version.string, "version.txt")
