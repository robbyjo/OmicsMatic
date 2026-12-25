#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Check each explicit manifest group against base R and retain input order.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2L, !file.exists(args[2L]))
manifest <- read.delim(args[1L], colClasses="character", check.names=FALSE)
answer <- list()
for (family in unique(manifest$family)) {
    rows <- manifest[manifest$family == family, , drop=FALSE]
    records <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
        source <- rows[i, ]
        file <- file.path(dirname(args[1L]), source$results)
        values <- read.table(file, header=TRUE, check.names=FALSE, colClasses="character")
        id <- switch(source$kind, gene="GENE", self="GENE_SET", "VARIABLE")
        data.frame(family=family, trait=source$trait, id=values[[id]],
                   p=as.numeric(values[[source$p_column]]))
    }))
    n <- as.integer(unique(rows$n_tests))
    method <- unique(rows$method)
    alpha <- as.numeric(unique(rows$alpha))
    stopifnot(length(n)==1L, length(method)==1L, length(alpha)==1L,
              n >= nrow(records), all(is.finite(records$p)))
    if (method=="bh") stopifnot(nrow(records)==n)
    adjusted <- switch(method,
                       bh=stats::p.adjust(records$p, "BH", n=n),
                       bonferroni=stats::p.adjust(records$p, "bonferroni", n=n),
                       fixed=rep(NA_real_, nrow(records)))
    records$significant <- if (method=="fixed") records$p < alpha else adjusted < alpha
    records$adjusted_p <- ifelse(is.na(adjusted), "NA", sprintf("%.17g", adjusted))
    answer[[length(answer)+1L]] <- records
}
write.table(do.call(rbind, answer), args[2L], sep="\t", quote=FALSE, row.names=FALSE)
