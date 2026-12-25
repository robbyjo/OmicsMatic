# SPDX-License-Identifier: GPL-3.0-or-later
# Independent finite-population reference. Each carrier class contributes
# its multiplicity times Pr(X >= threshold) to the expected number of genes.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
population <- as.integer(args[1L])
histogram <- read.delim(args[2L])
queries <- read.delim(args[3L])
stopifnot(population > 0L, all(histogram$carriers %in% seq_len(population)),
          all(histogram$genes > 0L), !anyDuplicated(histogram$carriers),
          all(queries$sample_size >= 0L & queries$sample_size <= population),
          all(queries$threshold %in% c(1L, 2L, 10L)))
queries$expected <- vapply(seq_len(nrow(queries)), function(i) {
    probability <- phyper(queries$threshold[i] - 1L, histogram$carriers,
                          population - histogram$carriers, queries$sample_size[i],
                          lower.tail = FALSE)
    sum(histogram$genes * probability)
}, numeric(1L))
stopifnot(all(is.finite(queries$expected)))
queries$expected <- sprintf("%.17g", queries$expected)
write.table(queries, args[4L], quote = FALSE, sep = "\t", row.names = FALSE)
cat(R.version.string, "\n")
