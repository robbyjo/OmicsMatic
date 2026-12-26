# SPDX-License-Identifier: GPL-3.0-or-later
# Independent, fixed-permutation control for WebGestalt's weighted GSEA.
# Scoring reference: bzhanglab/webgestalt_rust 6f5f8fac237417a4f5a2a09ce3ebf2e59e14a30c
# Rscript --vanilla webgestalt_reference.R ranks.tsv matched.gmt permutations.tsv new.tsv
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L, !file.exists(args[4]))
read_tsv <- function(path, header) {
    read.delim(path, header = header, quote = "", comment.char = "", na.strings = character(),
               colClasses = "character", check.names = FALSE, fill = FALSE, fileEncoding = "UTF-8")
}
ranks <- read_tsv(args[1], TRUE)
stopifnot(identical(names(ranks), c("gene", "score")))
genes <- ranks$gene
scores <- as.numeric(ranks$score)
n <- length(genes)
stopifnot(n >= 2L, all(nzchar(genes)), !anyDuplicated(genes), !any(grepl(";", genes)),
          all(is.finite(scores)), all(scores != 0), !is.unsorted(-scores))
weights <- abs(scores)
gmt <- strsplit(readLines(args[2], encoding = "UTF-8"), "\t", fixed = TRUE)
stopifnot(length(gmt) > 0L, all(lengths(gmt) >= 3L))
sets <- vapply(gmt, "[[", character(1), 1L)
stopifnot(all(nzchar(sets)), !anyDuplicated(sets))
orders <- as.matrix(read_tsv(args[3], FALSE))
stopifnot(nrow(orders) > 0L, ncol(orders) == n, all(grepl("^[0-9]+$", orders)))
storage.mode(orders) <- "integer"
for (i in seq_len(nrow(orders))) stopifnot(identical(sort.int(unname(orders[i, ])), seq_len(n)))

# Use ordinary double additions. R's cumulative sums may use extended precision,
# which can move a tied maximum to a later rank.
running <- function(member) {
    mass <- numeric(n)
    cumulative <- 0
    for (i in seq_len(n)) {
        if (member[i]) cumulative <- cumulative + weights[i]
        mass[i] <- cumulative
    }
    stopifnot(is.finite(cumulative), cumulative > 0)
    mass * (1 / cumulative) - cumsum(!member) * (1 / sum(!member))
}
ordered_sum <- function(x) {
    total <- 0
    for (v in x) total <- total + v
    total
}
score_set <- function(entry) {
    ids <- unique(entry[-c(1, 2)])
    stopifnot(all(ids %in% genes), length(ids) < n)
    member <- genes %in% ids
    path <- running(member)
    peak <- which.max(abs(path))
    es <- path[peak]
    # Report matching identifiers in rank order, separately from the upstream count.
    edge <- if (es > 0) seq_len(n) <= peak else seq_len(n) >= peak
    leading <- paste(genes[member & edge], collapse = ";")

    # A permutation assigns membership to fixed rank positions. Each assignment
    # changes the hit mass used to normalize that walk.
    null <- vapply(seq_len(nrow(orders)), function(i) {
        walk <- running(member[orders[i, ]])
        walk[which.max(abs(walk))]
    }, numeric(1))
    positive <- null[null >= 0]
    negative <- null[null <= 0]
    side <- if (es >= 0) positive else null[null < 0]
    p <- if (length(side)) sum(abs(side) >= abs(es)) / length(side) else 0
    eps <- 1e-6
    up <- ordered_sum(positive) / (length(positive) + eps) + eps
    down <- ordered_sum(negative) / (length(negative) - eps) - eps
    nes <- if (es >= 0) {
        if (length(positive)) es / up else 0
    } else {
        if (length(negative)) es / abs(down) else 0
    }
    list(es = es, nes = nes, p = p, peak = peak, leading_edge = leading,
         normalized = c(positive / up, negative / abs(down)))
}

fits <- lapply(gmt, score_set)
observed <- vapply(fits, "[[", numeric(1), "nes")
pooled <- unlist(lapply(fits, "[[", "normalized"), use.names = FALSE)
fdr <- vapply(observed, function(x) {
    # At zero WebGestalt compares a negative null tail to nonnegative observations.
    perm <- if (x > 0) pooled[pooled >= 0] else pooled[pooled < 0]
    current <- if (x >= 0) observed[observed >= 0] else observed[observed < 0]
    if (!length(perm)) return(0)
    numerator <- as.double(sum(abs(perm) >= abs(x))) * length(current)
    denominator <- as.double(sum(abs(current) >= abs(x))) * length(perm)
    min(1, numerator / denominator)
}, numeric(1))

decimals <- function(x) sprintf("%.17g", x)
result <- data.frame(set = sets, es = decimals(vapply(fits, "[[", numeric(1), "es")),
                     nes = decimals(observed), p = decimals(vapply(fits, "[[", numeric(1), "p")),
                     fdr = decimals(fdr), peak = vapply(fits, "[[", integer(1), "peak"),
                     leading_edge = vapply(fits, "[[", character(1), "leading_edge"))
stopifnot(!file.exists(args[4]))
write.table(result, args[4], sep = "\t", quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
