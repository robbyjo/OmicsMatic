#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Compare the graph before layout pruning. The list input follows RunUMAP.Neighbor.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
    stop("Use Rscript --vanilla uwot_knn.R neighbors.tsv LOCAL_CONNECTIVITY MIX EMPTY_DIR")
if (!requireNamespace("uwot", quietly = TRUE) || packageVersion("uwot") != "0.2.5") {
    message("SKIP3. Provide uwot 0.2.5 and its dependencies in the R library path.")
    quit(status = 3L)
}
connectivity <- as.numeric(args[[2L]])
mix <- as.numeric(args[[3L]])
out <- args[[4L]]
if (!is.finite(connectivity) || connectivity < 0 || !is.finite(mix) || mix < 0 || mix > 1)
    stop("Supply finite local connectivity >= 0 and a mix in [0,1]")
if (!dir.exists(out) || length(list.files(out, all.files = TRUE, no.. = TRUE)))
    stop("Supply an existing empty output directory")

tab <- read.delim(args[[1L]], colClasses = c("character", "integer", "character", "numeric"),
                  quote = "", comment.char = "", na.strings = character(), check.names = FALSE,
                  row.names = NULL, fill = FALSE, blank.lines.skip = FALSE, encoding = "UTF-8")
if (!identical(names(tab), c("cell", "rank", "neighbor", "distance")) || !nrow(tab) || anyNA(tab))
    stop("Expected cell, rank, neighbor, distance as four complete tab-separated columns")
groups <- rle(tab$cell)
ids <- groups$values
n <- length(ids)
k <- groups$lengths[1L]
if (anyDuplicated(ids) || any(!nzchar(ids)) || any(trimws(ids) != ids) ||
    k < 2L || k >= n || any(groups$lengths != k) || any(tab$rank != rep(seq_len(k), n)))
    stop("Group each cell once with the same consecutive ranks 1 through k")
idx <- match(tab$neighbor, ids)
if (anyNA(idx) || any(tab$neighbor == tab$cell) ||
    anyDuplicated((rep(seq_len(n), each = k) - 1) * as.double(n) + idx))
    stop("Every neighbor must be a known, distinct, nonself cell within its group")
if (any(!is.finite(tab$distance)) || any(tab$distance < 0) ||
    any(diff(tab$distance)[tab$rank[-1L] != 1L] < 0))
    stop("Supply finite nonnegative distances in nondecreasing order for each cell")

# Do not prepend self. uwot skips the first rank only in the bandwidth search.
nn <- list(idx = matrix(idx, nrow = n, byrow = TRUE),
           dist = matrix(tab$distance, nrow = n, byrow = TRUE))
# Call the two steps of fuzzy_simplicial_set separately to retain n_failures.
fit <- uwot:::smooth_knn_matrix(nn, local_connectivity = connectivity, ret_sigma = TRUE,
                                 n_threads = 1L)
graph <- uwot:::fuzzy_set_union(fit$matrix, set_op_mix_ratio = mix)
edges <- Matrix::summary(Matrix::triu(graph, k = 1L))
stopifnot(length(fit$sigma) == n, length(fit$rho) == n, length(fit$n_failures) == 1L,
          all(is.finite(fit$sigma)), all(is.finite(fit$rho)), all(is.finite(edges$x)))

write_new <- function(name, data) {
    con <- file(file.path(out, name), open = "wx", encoding = "UTF-8")
    on.exit(close(con))
    if (is.data.frame(data))
        write.table(data, con, sep = "\t", quote = FALSE, row.names = FALSE)
    else
        writeLines(data, con)
}
write_new("bandwidths.tsv", data.frame(obs_id = ids, sigma = sprintf("%.17g", fit$sigma),
                                       rho = sprintf("%.17g", fit$rho)))
write_new("graph.tsv", data.frame(source = ids[edges$i], target = ids[edges$j],
                                  weight = sprintf("%.17g", edges$x)))
write_new("failures.txt", sprintf("%d", fit$n_failures))
