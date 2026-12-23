#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R cross-check for the default pathfindR study settings.
# The full reference.R comparison also checks mapping and final aggregation.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L) {
  stop("Supply CANDIDATE PIN GMT MIN_SIZE. This check expects the other defaults.")
}
read_table <- function(name) {
  path <- file.path(args[1], paste0(name, ".tsv"))
  read.delim(path, sep = "\t", colClasses = "character", quote = "", comment.char = "",
             check.names = FALSE, na.strings = character(), fileEncoding = "UTF-8")
}
check_numbers <- function(actual, expected) {
  a <- as.numeric(actual)
  stopifnot(length(a) == length(expected), all(is.finite(a)), all(is.finite(expected)),
            all(abs(a - expected) <= 1e-10 * abs(expected)))
}
verify <- function() {
  minimum <- as.numeric(args[4])
  stopifnot(minimum %in% c(5, 10))
  edges <- read.delim(args[2], header = FALSE, quote = "", comment.char = "",
                      colClasses = "character", na.strings = character(), fileEncoding = "UTF-8")
  stopifnot(ncol(edges) == 3, all(edges[[2]] == "pp"))
  background <- unique(toupper(c(edges[[1]], edges[[3]])))
  n <- length(background)
  sets <- strsplit(readLines(args[3], encoding = "UTF-8"), "\t", fixed = TRUE)
  sets <- sets[lengths(sets) - 2L >= minimum & lengths(sets) - 2L <= 300L]
  ids <- vapply(sets, "[[", "", 1)
  stopifnot(length(ids) > 0L, !anyDuplicated(ids))
  genes <- lapply(sets, function(x) toupper(x[-(1:2)]))
  sig <- toupper(read_table("processed")$GENE)
  stopifnot(length(sig) >= 2L, all(sig %in% background))

  # A repeated symbol in a term affects the population margin only.
  members <- lapply(genes, unique)
  pool <- tabulate(rep(seq_along(ids), lengths(genes))[unlist(genes) %in% background], length(ids))
  term <- rep(seq_along(ids), lengths(members))
  symbol <- unlist(members)
  in_sig <- tabulate(term[symbol %in% sig], length(ids))
  in_graph <- tabulate(term[symbol %in% background], length(ids))
  fold <- (in_sig / length(sig)) / (in_graph / n)
  by_symbol <- split(term, symbol)
  # Integer subscripts avoid repeated string matching for large networks.
  key <- match(background, names(by_symbol))

  raw <- read_table("networks")
  raw <- raw[!(raw$score == "NA" & raw$genes == "NA"), , drop = FALSE]
  filters <- read_table("filters")
  hits <- read_table("hits")
  stopifnot(nrow(raw) == nrow(filters), identical(raw$iteration, filters$iteration))
  check_numbers(filters$score, as.numeric(raw$score))
  group <- split(seq_len(nrow(raw)), raw$iteration)
  threshold <- numeric(nrow(raw))
  number <- integer(nrow(raw))
  for (ii in group) {
    threshold[ii] <- quantile(as.numeric(raw$score[ii]), 0.8, names = FALSE, type = 7)
    number[ii] <- seq_along(ii)
  }
  check_numbers(filters$threshold, threshold)
  check_numbers(filters$network, number)
  unpack <- function(x) toupper(gsub("%25", "%", gsub("%2C", ",", x, fixed = TRUE), fixed = TRUE))
  nets <- lapply(strsplit(raw$genes, ",", fixed = TRUE), unpack)
  known <- background %in% sig
  pos <- match(unlist(nets), background)
  stopifnot(!anyNA(pos))
  counts <- tabulate(rep(seq_along(nets), lengths(nets))[known[pos]], length(nets))
  check_numbers(filters$hits, counts)
  keep <- as.numeric(raw$score) > threshold & counts >= max(2, 0.02 * length(sig))
  stopifnot(identical(filters$retained, ifelse(keep, "true", "false")))

  index <- 0L
  offsets <- c(0L, cumsum(lengths(nets)))
  for (i in which(keep)) {
    # Evaluate every adjusted hypothesis including terms with zero overlap.
    m <- nets[[i]]
    k <- key[pos[seq.int(offsets[i] + 1L, offsets[i + 1L])]]
    observed <- tabulate(unlist(by_symbol[k[!is.na(k)]]), length(ids))
    p <- phyper(observed - 1, pool, n - pool, length(m), lower.tail = FALSE)
    adjusted <- p.adjust(p, method = "bonferroni")
    passing <- which(adjusted <= 0.05)
    if (!length(passing)) next
    ix <- index + seq_along(passing)
    index <- index + length(ix)
    stopifnot(index <= nrow(hits), all(hits$iteration[ix] == raw$iteration[i]),
              all(as.integer(hits$network[ix]) == number[i]))
    # Compare by term ID so ties in individual network tests are harmless.
    actual <- match(hits$ID[ix], ids)
    stopifnot(!anyDuplicated(actual), setequal(actual, passing))
    check_numbers(hits$p_value[ix], p[actual])
    check_numbers(hits$adj_p[ix], adjusted[actual])
    check_numbers(hits$Fold_Enrichment[ix], fold[actual])
    rest <- setdiff(m, sig)
    annotations <- vapply(members[actual], function(g) paste(intersect(rest, g), collapse = ", "), "")
    stopifnot(identical(hits$non_Signif_Snw_Genes[ix], annotations))
  }
  stopifnot(index == nrow(hits))
  cat("networks\tretained\tterms\ttests\thits\n")
  cat(nrow(raw), sum(keep), length(ids), sum(keep) * length(ids), index, sep = "\t")
  cat("\n")
}
needed <- c(args[2:3], file.path(args[1], paste0(c("processed", "networks", "filters", "hits"), ".tsv")))
if (any(!file.exists(needed))) {
  message("SKIP3. Restore the missing input or candidate table. ", paste(needed[!file.exists(needed)], collapse = ", "))
  quit(status = 3L)
}
tryCatch(verify(), error = function(e) {
  message("FAIL2. Check input identity, default settings and network hit tables. ", conditionMessage(e))
  quit(status = 2L)
})
