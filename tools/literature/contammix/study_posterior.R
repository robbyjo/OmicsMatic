# Fit the original package on the full empirical count matrix using one worker.
args <- commandArgs(TRUE)
stopifnot(length(args) == 3L)
suppressPackageStartupMessages(library(contamMix))
options(mc.cores = 1L, digits = 17)
input <- read.table(args[[1L]], comment.char = "", fill = TRUE)
data <- contamMix:::x_loadMNtable(input)
set.seed(11L)
fit <- runChains(data, nChains = 2L, nIter = as.integer(args[[3L]]), alpha = .1, recordAll = FALSE)
con <- file(args[[2L]], "wt")
writeLines("chain\titeration\tauthentic\tlog_likelihood", con)
for (k in seq_along(fit$chains)) {
    m <- fit$chains[[k]]
    stopifnot(nrow(m) == as.integer(args[[3L]]), ncol(m) == 2L)
    out <- paste(k, seq_len(nrow(m)), sprintf("%.17g", m[, 2L]), sprintf("%.17g", m[, 1L]), sep = "\t")
    writeLines(out, con)
}
close(con)
