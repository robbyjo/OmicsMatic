# SPDX-License-Identifier: GPL-3.0-or-later
# Create a public human reference panel for a software comparison.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(2L, 3L), !file.exists(args[2L]))
full <- length(args) == 3L && args[3L] == "full"
if (length(args) == 3L && !full) stop("Third argument may be full")
suppressPackageStartupMessages(library(Biobase))
load(args[1L])
p <- pData(dset)
classes <- c("Cord blood", "N", "M", "CB", "CC")
selected <- as.character(p$detailed_description) %in% classes
stopifnot(all(table(factor(p$detailed_description[selected], levels = classes)) == 5))
x <- exprs(dset)[, selected, drop = FALSE]
v <- apply(x, 1L, var)
# The upstream expression release and regulon names supply the feature universe.
ids <- rownames(x)[order(-v, rownames(x), method = "radix")]
reg <- intersect(ids, names(regulon))
if (!full) {
    reg <- head(reg, 24)
    ids <- unique(c(head(ids, 512), reg))
}
stopifnot(length(reg) == (if (full) 621L else 24L), !anyDuplicated(rownames(x)), all(is.finite(x[ids, ])))
dir.create(args[2L], recursive = TRUE)
options(digits = 17, scipen = 99)
write.table(data.frame(gene = ids, x[ids, , drop = FALSE], check.names = FALSE),
            file.path(args[2L], "expression.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(reg, file.path(args[2L], "regulators.txt"))
write.table(data.frame(sample = rownames(p)[selected], class = p$detailed_description[selected]),
            file.path(args[2L], "groups.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(length(ids), "genes,", length(reg), "regulators,", ncol(x), "samples\n")
