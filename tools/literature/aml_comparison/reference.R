# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
tables <- read.delim(args[1L], check.names = FALSE)
stopifnot(identical(names(tables), c("a", "b", "c", "d")), nrow(tables) > 0L)
for (i in seq_len(nrow(tables))) {
    x <- matrix(as.integer(tables[i, ]), nrow = 2L, byrow = TRUE)
    p <- stats::fisher.test(x, alternative = "two.sided", conf.int = FALSE)$p.value
    cat(sprintf("%.17g\n", p))
}
