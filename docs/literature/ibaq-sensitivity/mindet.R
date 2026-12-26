# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla mindet.R WORK VERIFIED_IMPMINDET_R PRIMARY GRID
# The caller checks the upstream source hash before invoking R.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
work <- args[[1]]
receipt <- file.path(work, "r-check.tsv")
stopifnot(!file.exists(receipt))
upstream <- new.env()
source(args[[2]], local = upstream)
primary <- as.numeric(args[[3]])
probs <- sort(unique(c(primary, as.numeric(strsplit(args[[4]], ",", fixed = TRUE)[[1]]))),
              na.last = TRUE)
stopifnot(all(is.finite(probs)), all(probs >= 0 & probs <= 1))
options(digits = 17)

src <- read.delim(file.path(work, "input.tsv"), check.names = FALSE, quote = "",
                  na.strings = c("", "NA"), colClasses = c("character", rep("numeric", 15)))
raw <- as.matrix(src[, -1])
stopifnot(nrow(raw) == 472, all(raw >= 0, na.rm = TRUE))
raw[raw == 0] <- NA_real_
arms <- sub("_[123]$", "", colnames(raw))
groups <- unique(arms)
stopifnot(identical(groups, c("WT", "A110T", "L266S", "G267S", "R359C")),
          all(table(arms) == 3L))
keep <- Reduce("&", lapply(groups, function(g) rowSums(!is.na(raw[, arms == g])) >= 2))
observed <- log2(raw[keep, , drop = FALSE])
id <- src[[1]][keep]
miss <- is.na(observed)
stopifnot(length(id) == 168, sum(miss) == 95)

# Read strings so booleans, group labels and whole protein identifiers are checked literally.
verify <- function(name, expected, subset = FALSE) {
    actual <- read.delim(file.path(work, "java", paste0(name, ".tsv")), check.names = FALSE,
                         colClasses = "character", na.strings = character(), quote = "", fill = FALSE)
    stopifnot(nrow(actual) == nrow(expected), !anyDuplicated(names(actual)))
    if (subset) actual <- actual[names(expected)]
    stopifnot(identical(names(actual), names(expected)))
    worst <- 0
    for (key in names(expected)) {
        x <- expected[[key]]
        y <- actual[[key]]
        if (is.numeric(x)) {
            y <- as.numeric(y)
            err <- abs(x - y)
            ok <- is.finite(x) & is.finite(y) & err <= 1e-10 * pmax(1, abs(x), abs(y))
            if (is.integer(x)) ok <- ok & (x == y)
            worst <- max(worst, err)
        } else {
            if (is.logical(x)) x <- tolower(as.character(x))
            ok <- x == y
        }
        bad <- which(!ok | is.na(ok))
        if (length(bad)) stop(sprintf("%s.tsv row %d column %s differs from R", name, bad[1], key))
    }
    data.frame(table = name, rows = nrow(expected), fields = ncol(expected), max_abs_error = worst)
}

test <- function(x, g, pooled) {
    t(vapply(seq_along(id), function(i) {
        fit <- t.test(x[i, arms == g], x[i, arms == "WT"], var.equal = pooled,
                      alternative = "two.sided", paired = FALSE)
        c(fit$estimate[1] - fit$estimate[2], fit$stderr, fit$parameter, fit$statistic, fit$p.value)
    }, numeric(5)))
}

at_quantile <- function(q) {
    threshold <- apply(observed, 2, quantile, probs = q, type = 7, na.rm = TRUE, names = FALSE)
    # Always start with the retained observations, never another completed matrix.
    filled <- as.matrix(upstream$impute.MinDet(observed, q = q))
    manual <- observed
    manual[miss] <- threshold[col(observed)[miss]]
    stopifnot(identical(dim(filled), dim(observed)), all(is.finite(filled)), all(filled == manual))
    quantiles <- data.frame(q = q, primary = q == primary, sample = colnames(observed),
                            observed = colSums(!miss), missing = colSums(miss), log2_value = threshold)
    contrasts <- do.call(rbind, lapply(groups[-1], function(g) {
        p <- test(filled, g, TRUE)
        w <- test(filled, g, FALSE)
        stopifnot(all(is.finite(p)), all(is.finite(w)), all(p[, 1] == w[, 1]))
        magnitude <- abs(p[, 1]) >= log2(1.5)
        data.frame(q = q, primary = q == primary, protein_id = id, group = g, reference = "WT",
                   imputed_group = rowSums(miss[, arms == g]),
                   imputed_reference = rowSums(miss[, arms == "WT"]),
                   difference = p[, 1], pooled_se = p[, 2], pooled_df = p[, 3], pooled_t = p[, 4],
                   pooled_p = p[, 5], pooled_pass = magnitude & p[, 5] < 0.05,
                   welch_se = w[, 2], welch_df = w[, 3], welch_t = w[, 4],
                   welch_p = w[, 5], welch_pass = magnitude & w[, 5] < 0.05)
    }))
    list(quantiles = quantiles, contrasts = contrasts, matrix = if (q == primary) manual)
}
grid <- lapply(probs, at_quantile)
baseline <- grid[[match(primary, probs)]]
base <- baseline$contrasts
stopifnot(nrow(base) == 672, sum(base$imputed_group + base$imputed_reference > 0) == 134)
quantiles <- do.call(rbind, lapply(grid, "[[", "quantiles"))
contrasts <- do.call(rbind, lapply(grid, function(trial) {
    x <- trial$contrasts
    x$pooled_changed <- x$pooled_pass != base$pooled_pass
    x$welch_changed <- x$welch_pass != base$welch_pass
    x
}))

# Each column of a trajectory contains a complete set of comparisons for one q.
trajectory <- function(field) matrix(contrasts[[field]], nrow = nrow(base), ncol = length(probs))
stability <- base[c("protein_id", "group", "reference", "imputed_group", "imputed_reference")]
stability$settings <- length(probs)
stability$min_difference <- apply(trajectory("difference"), 1, min)
stability$max_difference <- apply(trajectory("difference"), 1, max)
for (model in c("pooled", "welch")) {
    passes <- rowSums(trajectory(paste0(model, "_pass")))
    p <- trajectory(paste0(model, "_p"))
    stability[[paste0(model, "_passes")]] <- passes
    stability[[paste0(model, "_min_p")]] <- apply(p, 1, min)
    stability[[paste0(model, "_max_p")]] <- apply(p, 1, max)
    stability[[paste0(model, "_status")]] <- ifelse(passes == 0, "NEVER",
        ifelse(passes == length(probs), "ALWAYS", "CHANGES"))
}

totals <- do.call(rbind, lapply(grid, function(trial) {
    do.call(rbind, lapply(groups[-1], function(g) {
        x <- trial$contrasts[base$group == g, ]
        b <- base[base$group == g, ]
        data.frame(q = x$q[1], group = g, reference = "WT", contrasts = nrow(x),
                   affected = sum(x$imputed_group + x$imputed_reference > 0),
                   pooled_pass = sum(x$pooled_pass),
                   pooled_gained = sum(x$pooled_pass & !b$pooled_pass),
                   pooled_lost = sum(!x$pooled_pass & b$pooled_pass),
                   welch_pass = sum(x$welch_pass),
                   welch_gained = sum(x$welch_pass & !b$welch_pass),
                   welch_lost = sum(!x$welch_pass & b$welch_pass))
    }))
}))

# Check the ordinary, single-quantile files separately, including both filled models.
main <- base[c("protein_id", "group", "reference")]
main$observed_group <- 3 - base$imputed_group
main$observed_reference <- 3 - base$imputed_reference
for (model in c("pooled", "welch")) {
    main[[paste0("filled_", model, "_difference")]] <- base$difference
    for (field in c("se", "df", "t", "p", "pass")) {
        key <- paste0(model, "_", field)
        main[[paste0("filled_", key)]] <- base[[key]]
    }
}
main$variance_changed <- base$pooled_pass != base$welch_pass
checks <- rbind(
    verify("matrix", data.frame(protein_id = id, baseline$matrix, check.names = FALSE)),
    verify("contrasts", main, subset = TRUE),
    verify("mindet-quantiles", quantiles),
    verify("mindet-contrasts", contrasts),
    verify("mindet-stability", stability),
    verify("mindet-summary", totals)
)
write.table(checks, receipt, sep = "\t", quote = FALSE, row.names = FALSE)
