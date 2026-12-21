#!/usr/bin/env Rscript
# Compare one complete native result table with the supplied limma source.
# Usage: Rscript --vanilla compare.R folder limmaSourceDir mode alternative type family seed nsim correlation df
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 10L)
folder <- args[1L]
source(file.path(args[2L], "geneset-wilcox.R"))
source(file.path(args[2L], "rankSumTestWithCorrelation.R"))
mode <- match.arg(args[3L], c("rank", "simulation", "correlated"))
alternative <- match.arg(args[4L], c("mixed", "either", "down", "up", "less", "greater", "two.sided"))
alternative <- switch(alternative, less = "down", greater = "up", two.sided = "either", alternative)
type <- match.arg(tolower(args[5L]), c("auto", "t", "f"))
family <- match.arg(args[6L], c("set", "column", "all"))
rho <- 0
df <- Inf
if (mode == "correlated") {
    rho <- as.numeric(args[9L])
    df <- as.numeric(args[10L])
    stopifnot(alternative != "mixed", rho >= -1, rho <= 1, df > 0)
}
if (mode == "simulation") {
    nsim <- as.integer(args[8L])
    stopifnot(nsim > 0L)
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(as.integer(args[7L]))
}

# Read identifiers literally, including leading zeros and the identifier NA.
read_tsv <- function(path) {
    read.delim(file.path(folder, path), quote = "", comment.char = "", fill = FALSE,
               check.names = FALSE, na.strings = NULL, colClasses = "character", fileEncoding = "UTF-8")
}
scores <- read_tsv("statistics.tsv")
members <- read_tsv("gene-sets.tsv")
out <- read_tsv("out/results.tsv")
stopifnot(identical(names(members), c("set_id", "feature_id")),
          identical(names(out), c("statistic_id", "set_id", "type", "alternative",
                                  "n_selected", "n_background", "mean_rank", "U", "variance",
                                  "less", "greater", "p_value", "log_p", "bh", "status")),
          names(scores)[1L] == "feature_id", ncol(scores) > 1L, nrow(scores) > 0L,
          !anyDuplicated(names(scores)), !anyDuplicated(scores$feature_id),
          nrow(members) > 0L, !anyDuplicated(members))
columns <- names(scores)[-1L]
sets <- unique(members$set_id)
index <- match(members$feature_id, scores$feature_id)
stopifnot(!anyNA(index))
indices <- split(index, match(members$set_id, sets))
stopifnot(identical(out$statistic_id, rep(columns, each = length(sets))),
          identical(out$set_id, rep(sets, times = length(columns))),
          all(out$alternative == alternative))
n <- nrow(scores)
rows <- nrow(out)
fields <- names(out)[5L:14L]
expected <- matrix(NA_real_, nrow = rows, ncol = length(fields), dimnames = list(NULL, fields))

# Evaluate the rank diagnostics that limma does not return. Use pt(log.p = TRUE)
# so the log test is independent of any rounding or underflow of the raw tails.
rank_details <- function(ranks, tie_factor, selected, rho, df, either) {
    m <- as.double(length(selected))
    k <- length(ranks) - m
    u <- m * k + m * (m + 1) / 2 - sum(ranks[selected])
    variance <- if (rho == 0 || m == 1) {
        m * k * (length(ranks) + 1) / 12
    } else {
        m * k * (asin(1) + asin(.5) * (k - 1) +
                 (m - 1) * (asin(rho / 2) * (k - 1) + asin((1 + rho) / 2))) / (2 * pi)
    }
    variance <- variance * tie_factor
    z <- (u - m * k / 2 + .5) / sqrt(variance)
    if (either) z <- min(z, (m * k / 2 - u + .5) / sqrt(variance))
    c(mean(ranks[selected]), u, variance, pt(z, df, log.p = TRUE) + if (either) log(2) else 0)
}

row <- 0L
for (column in columns) {
    x <- as.numeric(scores[[column]])
    stopifnot(all(is.finite(x)))
    kind <- type
    if (kind == "auto") kind <- if (all(x >= 0) || all(x <= 0)) "f" else "t"
    if (mode != "simulation") {
        transformed <- switch(alternative, mixed = abs(x), down = -x, x)
        ranks <- rank(transformed)
        counts <- as.double(table(ranks))
        tie_factor <- if (n == 1L) 1 else 1 - sum(counts^3 - counts) / (n^3 - n)
    }
    for (selected in indices) {
        row <- row + 1L
        stopifnot(out$type[row] == kind)
        expected[row, c("n_selected", "n_background")] <- c(length(selected), n - length(selected))
        if (mode == "simulation") {
            # Exactly one call per row. Do not restart the RNG between sets or columns.
            p <- geneSetTest(selected, x, alternative, type, ranks.only = FALSE, nsim = nsim)
            expected[row, "log_p"] <- log(p)
        } else {
            tails <- rankSumTestWithCorrelation(selected, transformed, correlation = rho, df = df)
            expected[row, c("less", "greater")] <- tails[c("less", "greater")]
            expected[row, c("mean_rank", "U", "variance", "log_p")] <-
                rank_details(ranks, tie_factor, selected, rho, df, alternative == "either")
            p <- if (alternative == "either") 2 * min(tails) else unname(tails["greater"])
            if (mode == "rank") {
                direct <- geneSetTest(selected, x, alternative, type, ranks.only = TRUE)
                wrapper <- wilcoxGST(selected, x, alternative = alternative, type = type)
                stopifnot(direct == wrapper, direct == p)
                p <- direct
            }
        }
        expected[row, "p_value"] <- p
    }
}

# No prefiltering or clipping, including doubled rank tails greater than one.
groups <- switch(family, set = match(out$set_id, sets), column = match(out$statistic_id, columns),
                 all = rep(1L, rows))
for (group in split(seq_len(rows), groups))
    expected[group, "bh"] <- stats::p.adjust(expected[group, "p_value"], method = "BH")

checks <- 0L
max_abs <- max_log <- 0
for (field in fields) {
    actual <- out[[field]]
    reference <- unname(expected[, field])
    if (!identical(actual == "NA", is.na(reference))) stop("Unexpected NA pattern in ", field)
    used <- which(!is.na(reference))
    if (!length(used)) next
    observed <- as.numeric(actual[used])
    ref <- reference[used]
    stopifnot(all(is.finite(observed)), all(is.finite(ref)))
    err <- abs(observed - ref)
    checks <- checks + length(used)
    if (field == "log_p") {
        max_log <- max(max_log, err)
        allowed <- 5e-10 + 5e-14 * abs(ref)
    } else {
        max_abs <- max(max_abs, err)
        allowed <- if (field %in% c("variance", "less", "greater", "p_value", "bh")) {
            5e-11 * abs(ref)
        } else 0
    }
    bad <- err > allowed
    if (field == "p_value") bad <- bad | ((observed > 1) != (ref > 1))
    if (any(bad)) {
        i <- which(bad)[1L]
        stop(sprintf("%s at row %d expected %.17g but got %.17g", field, used[i], ref[i], observed[i]))
    }
}
cat(sprintf("%d\t%d\t%.17g\t%.17g\t%d\n", rows, checks, max_abs, max_log,
            sum(expected[, "p_value"] > 1)))
