# Cross-check with public Rmpfr probability functions using separate formulas.
suppressPackageStartupMessages(library(Rmpfr))
stopifnot(packageDescription("Rmpfr")$Version == "0.9-4")
target <- commandArgs(trailingOnly=TRUE)[1]
tails <- read.delim(file.path(target,"tails","results.tsv"), colClasses="character")
m <- function(x) mpfr(x, 512)
checks <- vapply(seq_len(nrow(tails)), function(i) {
    t <- tails[i, ]
    x <- m(t$value)
    reference <- switch(t$kind,
        p = x,
        wald = 2 * pnorm(abs(x / m(t$aux)), lower.tail=FALSE),
        z = 2 * pnorm(abs(x), lower.tail=FALSE),
        chisq = {
            shape <- m(t$aux) / 2
            igamma(shape, x/2) / gamma(shape)
        })
    isTRUE(abs(m(t$p)/reference-1) < m("1e-56"))
}, logical(1))
stopifnot(all(checks), length(checks) == 10L)
cat("Direct Rmpfr checks passed", sum(checks), "\n")
