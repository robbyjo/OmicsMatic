# SPDX-License-Identifier: GPL-3.0-or-later
# Independent matrix algebra using the supplied trait order and all off-diagonal fits.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1)
d <- args[1]
read_table <- function(name) read.delim(file.path(d, name), check.names = FALSE,
                                        colClasses = "character", quote = "", comment.char = "")
h <- read_table("h2.tsv")
traits <- h$trait
n <- length(traits)
h2 <- as.numeric(h$h2)
stopifnot(!anyDuplicated(traits), all(is.finite(h2)), all(h2 >= 0 & h2 <= 1))
p <- read_table("pairs.tsv")
a <- match(p$trait1, traits)
b <- match(p$trait2, traits)
stopifnot(!anyNA(c(a,b)), all(a!=b), nrow(p)==choose(n,2),
          !anyDuplicated(cbind(pmin(a,b),pmax(a,b)), MARGIN=1))
symmetric <- function(values) {
    m <- diag(n)
    m[cbind(a,b)] <- as.numeric(values)
    m[cbind(b,a)] <- as.numeric(values)
    stopifnot(all(is.finite(m)))
    m
}
G <- diag(sqrt(h2)) %*% symmetric(p$rg) %*% diag(sqrt(h2))
E <- diag(sqrt(1-h2)) %*% symmetric(p$gcov_intercept) %*% diag(sqrt(1-h2))
for (key in c("gencov", "envcov", "total")) {
    m <- switch(key, gencov=G, envcov=E, total=G+E)
    con <- file(file.path(d, paste0(key,".reference.tsv")), open="wt")
    writeLines(paste(traits, collapse="\t"), con)
    for (i in seq_len(n)) writeLines(paste(sprintf("%.17g",m[i,]), collapse="\t"), con)
    close(con)
}
