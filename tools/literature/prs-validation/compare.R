#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Reference for complete paired panels with nonconstant model differences.
# Rscript --vanilla compare.R input.tsv result_dir

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Use Rscript --vanilla compare.R input.tsv result_dir")
options(warn = 2)

read_table <- function(file, header, key) {
    x <- read.delim(file, colClasses = "character", check.names = FALSE, row.names = NULL,
                    na.strings = character(), comment.char = "", fill = FALSE, fileEncoding = "UTF-8")
    fields <- strsplit(header, " ", fixed = TRUE)[[1L]]
    if (!identical(names(x), fields) || !nrow(x) || anyNA(x) || any(x == ""))
        stop("Check header and complete records in ", file)
    if (anyDuplicated(x[strsplit(key, " ", fixed = TRUE)[[1L]]]))
        stop("Repeated key in ", file)
    x
}

input <- read_table(args[1L], "panel metric trait model estimate", "panel metric trait model")
ranks <- read_table(file.path(args[2L], "ranks.tsv"),
                    "panel metric trait model estimate rank leader status reason", "panel metric trait model")
models <- read_table(file.path(args[2L], "models.tsv"),
                     "panel metric model n skipped mean median mean_rank first tied_first auc_gt_055",
                     "panel metric model")
pairs <- read_table(file.path(args[2L], "pairs.tsv"),
                    paste("panel metric baseline alternative n skipped wins losses ties mean_base mean_alt",
                          "mean_delta median_delta ratio_n mean_ratio ratio_of_means sd_delta t df p",
                          "lower upper status reason"),
                    "panel metric baseline alternative")

order_models <- unique(input$model)
m <- length(order_models)
panels <- unique(input[c("panel", "metric")])
stopifnot(m >= 2L, nrow(ranks) == nrow(input), nrow(models) == nrow(panels) * m,
          nrow(pairs) == nrow(panels) * choose(m, 2L),
          all(ranks$status == "OK"), all(ranks$reason == "OK"),
          all(pairs$status == "OK"), all(pairs$reason == "OK"))

check_numeric <- function(actual, expected, field) {
    stopifnot(length(actual) == length(expected), identical(actual == "NA", unname(is.na(expected))))
    keep <- !is.na(expected)
    a <- as.numeric(actual[keep])
    b <- expected[keep]
    # No absolute floor for tail probabilities. A tiny positive P must never pass as zero.
    exact <- field %in% c("n", "skipped", "wins", "losses", "ties", "rank", "first",
                          "tied_first", "auc_gt_055", "ratio_n", "df")
    tolerance <- if (exact) 0 else if (field == "p") 1e-9 * abs(b) else 1e-13 + 1e-10 * abs(b)
    if (any(!is.finite(a) | !is.finite(b) | abs(a - b) > tolerance))
        stop("Reference mismatch in ", field, " for ", panel, " / ", metric)
}

for (g in seq_len(nrow(panels))) {
    panel <- panels$panel[g]
    metric <- panels$metric[g]
    select <- function(d) d[d$panel == panel & d$metric == metric, , drop = FALSE]
    data <- select(input)
    traits <- unique(data$trait)
    n <- length(traits)
    # Match the original strings separately, including leading zeros and underscores.
    by_cell <- function(d) {
        i <- match(d$trait, traits)
        j <- match(d$model, order_models)
        stopifnot(nrow(d) == n * m, !anyNA(i), !anyNA(j))
        d[order(j, i), , drop = FALSE]
    }
    stopifnot(n >= 2L)
    scores <- matrix(as.numeric(by_cell(data)$estimate), nrow = n, ncol = m)
    stopifnot(all(is.finite(scores)))
    position <- t(apply(scores, 1L, function(x) rank(-x, ties.method = "average")))
    top <- scores == apply(scores, 1L, max)
    winners <- rowSums(top)
    r <- by_cell(select(ranks))
    check_numeric(r$estimate, as.vector(scores), "estimate")
    check_numeric(r$rank, as.vector(position), "rank")
    stopifnot(all(r$leader == ifelse(as.vector(top), "true", "false")))

    s <- select(models)
    stopifnot(nrow(s) == m, setequal(s$model, order_models))
    s <- s[match(order_models, s$model), , drop = FALSE]
    stats <- list(n = rep(n, m), skipped = rep(0, m), mean = colMeans(scores),
                  median = apply(scores, 2L, median), mean_rank = colMeans(position),
                  first = colSums(top & winners == 1L), tied_first = colSums(top & winners > 1L),
                  auc_gt_055 = if (metric == "auc") colSums(scores > 0.55) else rep(NA_real_, m))
    for (field in names(stats)) check_numeric(s[[field]], stats[[field]], field)

    p <- select(pairs)
    stopifnot(nrow(p) == choose(m, 2L))
    for (i in seq_len(m - 1L)) for (j in seq.int(i + 1L, m)) {
        row <- p[p$baseline == order_models[i] & p$alternative == order_models[j], , drop = FALSE]
        stopifnot(nrow(row) == 1L)
        a <- scores[, i]
        b <- scores[, j]
        delta <- b - a
        keep <- a != 0
        test <- t.test(b, a, paired = TRUE, alternative = "two.sided", conf.level = 0.95)
        stats <- list(n = n, skipped = 0, wins = sum(b > a), losses = sum(b < a), ties = sum(b == a),
                      mean_base = mean(a), mean_alt = mean(b), mean_delta = mean(delta),
                      median_delta = median(delta), ratio_n = sum(keep),
                      mean_ratio = if (any(keep)) mean(b[keep] / a[keep]) else NA_real_,
                      ratio_of_means = if (mean(a) != 0) mean(b) / mean(a) else NA_real_,
                      sd_delta = sd(delta), t = test$statistic, df = test$parameter,
                      p = test$p.value, lower = test$conf.int[1L], upper = test$conf.int[2L])
        for (field in names(stats)) check_numeric(row[[field]], stats[[field]], field)
    }
}
cat(R.version.string, "\n", sep = "")
