# Derive clade support and heterochronous node heights from the deposited Newick samples using ape.
library(ape)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3) stop("Usage: Rscript hominin_reference.R INPUT_NEWICK AUTHOR_CONSENSUS NEW_OUTPUT_DIR")
if (file.exists(args[3]) || !dir.create(args[3], recursive = TRUE)) stop("Select a new output directory")
options(digits = 17)
trees <- read.tree(args[1])
stopifnot(length(trees) == 9002L)
taxa <- sort(trees[[1]]$tip.label, method = "radix")
n <- length(taxa)
stopifnot(n == 25L)

# Encode a clade as the exact set of leaves it contains. Twenty-five taxa fit in an R integer.
tree.values <- function(tree) {
    stopifnot(setequal(tree$tip.label, taxa), is.rooted(tree))
    tree <- reorder.phylo(tree, "postorder")
    mask <- integer(n + tree$Nnode)
    mask[seq_len(n)] <- bitwShiftL(1L, match(tree$tip.label, taxa) - 1L)
    for (i in seq_len(nrow(tree$edge))) {
        parent <- tree$edge[i, 1]
        child <- tree$edge[i, 2]
        mask[parent] <- bitwOr(mask[parent], mask[child])
    }
    stopifnot(!anyDuplicated(mask), all(mask > 0L), mask[n+1L] == 2^n-1)
    depth <- node.depth.edgelength(tree)
    list(mask = mask, height = max(depth[seq_len(n)]) - depth)
}

total.nodes <- 2L*n - 1L
keys <- matrix(0L, total.nodes, length(trees))
heights <- matrix(0.0, total.nodes, length(trees))
for (i in seq_along(trees)) {
    values <- tree.values(trees[[i]])
    stopifnot(length(values$mask) == total.nodes)
    keys[,i] <- values$mask
    heights[,i] <- values$height
}
observed <- sort(unique(as.vector(keys)))
index <- matrix(match(keys, observed), nrow = total.nodes)
counts <- tabulate(index, nbins = length(observed))
log.support <- log(counts / length(trees))
scores <- colSums(matrix(log.support[index], nrow = total.nodes))
by.clade <- split(as.vector(heights), factor(index, levels = seq_along(observed)))
hpd <- function(values) {
    values <- sort(values)
    width <- max(1L, as.integer(floor(0.95*length(values) + 0.5)))
    start <- seq_len(length(values) - width + 1L)
    k <- which.min(values[start + width - 1L] - values[start])
    c(values[k], values[k+width-1L])
}
bounds <- vapply(by.clade, hpd, numeric(2))
label <- function(mask) paste(taxa[bitwAnd(mask, bitwShiftL(1L, seq_len(n)-1L)) != 0L], collapse = "|")
clades <- data.frame(taxa = vapply(observed, label, ""), count = counts, posterior = counts/length(trees),
                    mean = vapply(by.clade, mean, 0.0), median = vapply(by.clade, median, 0.0),
                    hpd_lo = bounds[1,], hpd_hi = bounds[2,], minimum = vapply(by.clade, min, 0.0), maximum = vapply(by.clade, max, 0.0))
emit <- function(d, name) write.table(d, file.path(args[3], name), sep = "\t", row.names = FALSE, quote = FALSE)
emit(clades, "clades.tsv")
emit(data.frame(input_tree=seq_along(trees), score=scores), "scores.tsv")
author <- tree.values(read.nexus(args[2]))
author.index <- match(author$mask, observed)
emit(data.frame(taxa=vapply(author$mask,label,""), support=ifelse(is.na(author.index),0,counts[author.index]/length(trees)),
                author_consensus_height=author$height), "author-consensus.tsv")
writeLines(paste("ape", packageVersion("ape")), file.path(args[3], "version.txt"))
