#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Rscript --vanilla verify_pooling.R JAVA JAR NEW_DIR
# Synthetic aggregate strata only. The original study and cohort fits are not replayed.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Supply JAVA JAR NEW_DIR")
java <- if (file.exists(args[1])) normalizePath(args[1]) else unname(Sys.which(args[1]))
jar <- normalizePath(args[2], mustWork = TRUE)
root <- args[3]
if (!nzchar(java)) stop("Java executable unavailable")
if (file.exists(root) || !dir.create(root)) stop("Choose a new, writable output directory")
root <- normalizePath(root)
options(digits = 17, OutDec = ".")
seed <- 470236L
set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")

# Columns here are case carriers, case noncarriers, control carriers and control noncarriers.
binary <- list(
    zero_or = rbind(c(0, 5, 1, 21), c(0, 16, 4, 35)),
    infinite_or = rbind(c(2, 3, 0, 17), c(1, 13, 0, 40)),
    opposing = rbind(c(0, 7, 2, 8), c(2, 8, 0, 7), c(1, 8, 1, 8)),
    rare = rbind(c(0, 70, 1, 150), c(1, 56, 0, 50), c(0, 20, 1, 47), c(1, 30, 0, 80)),
    balanced = rbind(c(2, 8, 2, 8), c(3, 9, 3, 9)),
    small_delta = rbind(c(1, 4, 1, 5), c(2, 6, 2, 7)),
    narrow = rbind(c(1, 4, 0, 1), c(0, 5, 1, 1)),
    strong = rbind(c(11, 7, 2, 45), c(13, 12, 1, 42), c(5, 5, 1, 31))
)
quantitative <- list(
    equal = cbind(beta = c(0.5, 0.5), se = c(0.125, 0.125)),
    null = cbind(beta = c(-0.25, 0.25), se = c(0.125, 0.125)),
    disparate = cbind(beta = c(-0.4, 0.6, -0.3), se = c(0.05, 1.2, 0.7)),
    precise = cbind(beta = c(0.12, 0.11, 0.13, 0.08, 0.19), se = c(0.01, 0.1, 0.04, 0.03, 0.13))
)
for (j in seq_len(80L)) {
    k <- 2L + (j - 1L) %% 4L
    name <- sprintf("random%03d", j)
    cases <- sample(5:55, k, replace = TRUE)
    controls <- sample(6:95, k, replace = TRUE)
    rates <- if (j %% 3L == 0L) c(0.01, 0.025) else c(0.04, 0.35)
    a <- rbinom(k, cases, runif(k, rates[1], rates[2]))
    c0 <- rbinom(k, controls, runif(k, rates[1], rates[2]))
    # Ensure each stratum has nonconstant margins, including the sparse cases.
    c0[a + c0 == 0] <- 1
    c0[a + c0 == cases + controls] <- 0
    binary[[name]] <- cbind(a, cases - a, c0, controls - c0)
    quantitative[[name]] <- cbind(beta = rnorm(k, 0.04, 0.24), se = runif(k, 0.04, 0.45))
}

columns <- c("trait", "gene", "mask", "eligible", "informative", "method", "estimate",
             "lower", "upper", "se", "statistic", "p", "corrected_statistic", "corrected_p",
             "q", "q_p", "i_squared", "status", "asymptotic_statistic", "asymptotic_p", "asymptotic_or",
             "log10_p", "refined_or", "refined_lower", "refined_upper")
write_tsv <- function(x, file) {
    write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
run_pooled <- function(mode, groups, fields) {
    keys <- data.frame(trait = sprintf("trait%03d", seq_along(groups)),
                       gene = names(groups), mask = "mask1")
    rows <- lapply(seq_along(groups), function(i) {
        m <- groups[[i]]
        colnames(m) <- fields
        data.frame(keys[rep(i, nrow(m)), , drop = FALSE], ancestry = paste0("A", seq_len(nrow(m))),
                   m, row.names = NULL, check.names = FALSE)
    })
    input <- file.path(root, paste0(mode, ".tsv"))
    dest <- file.path(root, mode)
    write_tsv(do.call(rbind, rows), input)
    code <- system2(java, c("-jar", shQuote(jar), "ukb-collapse-meta", mode, "--input", shQuote(input),
                            "--out", shQuote(dest), "--no-config", "--no-log"))
    if (code != 0L) stop(mode, " exited ", code, ". Check WARNINGS.md in ", dest)
    tab <- read.delim(file.path(dest, "pooled.tsv"), quote = "", comment.char = "", check.names = FALSE,
                      colClasses = "character", na.strings = NULL)
    stopifnot(identical(names(tab), columns), nrow(tab) == length(groups))
    for (key in names(keys)) stopifnot(identical(tab[[key]], keys[[key]]))
    sizes <- as.character(vapply(groups, nrow, integer(1)))
    stopifnot(identical(tab$eligible, unname(sizes)), identical(tab$informative, unname(sizes)),
              all(tab$method == if (mode == "binary") "EXACT_CMH" else "IVW"),
              all(nzchar(tab$status)), all(tab$status != "NA"))
    tab
}
bin <- run_pooled("binary", binary, c("case_carriers", "case_noncarriers",
                                      "control_carriers", "control_noncarriers"))
quant <- run_pooled("quantitative", quantitative, c("beta", "se"))

# R uses uniroot's default tolerance on the odds scale below one and the
# reciprocal scale above one. Compare in those coordinates, retaining 0 and Inf.
check <- function(row, field, target, root_scale = FALSE) {
    token <- row[[field]]
    value <- suppressWarnings(as.numeric(token))
    target <- unname(as.numeric(target))
    if (is.na(value) || is.na(target)) {
        ok <- token == "NA" && is.na(target)
        error <- 0
    } else if (!is.finite(value) || !is.finite(target)) {
        ok <- identical(value, target)
        error <- 0
    } else if (root_scale) {
        error <- if (target > 1 && value > 0) abs(1 / value - 1 / target) else abs(value - target)
        ok <- if (target == 0) value == 0 else value > 0 && error <= 1.1 * .Machine$double.eps^0.25
    } else if (field %in% c("p", "q_p", "asymptotic_p", "corrected_p")) {
        error <- abs(value - target) / max(abs(target), 1e-280)
        ok <- value >= 0 && value <= 1 && error <= 2e-8
    } else {
        error <- abs(value - target) / max(1, abs(target))
        ok <- error <= 2e-10
    }
    if (!isTRUE(ok)) stop(row$method, " ", row$gene, " ", field, " differs. R gave ",
                          format(target, digits = 17), " and Java gave ", token)
    error
}

check_binary <- function(i) {
    m <- binary[[i]]
    x <- array(0, c(2L, 2L, nrow(m)))
    for (s in seq_len(nrow(m))) x[, , s] <- matrix(m[s, ], nrow = 2L, byrow = TRUE)
    exact <- stats::mantelhaen.test(x, exact = TRUE, conf.level = 0.95)
    plain <- stats::mantelhaen.test(x, exact = FALSE, correct = FALSE)
    corrected <- stats::mantelhaen.test(x, exact = FALSE, correct = TRUE)
    row <- bin[i, ]
    c(estimate = check(row, "estimate", exact$estimate, TRUE),
      lower = check(row, "lower", exact$conf.int[1], TRUE),
      upper = check(row, "upper", exact$conf.int[2], TRUE),
      p = check(row, "p", exact$p.value),
      asymptotic_statistic = check(row, "asymptotic_statistic", plain$statistic),
      asymptotic_p = check(row, "asymptotic_p", plain$p.value),
      asymptotic_or = check(row, "asymptotic_or", plain$estimate),
      corrected_statistic = check(row, "corrected_statistic", corrected$statistic),
      corrected_p = check(row, "corrected_p", corrected$p.value))
}

check_quantitative <- function(i) {
    m <- quantitative[[i]]
    weights <- 1 / m[, 2]^2
    estimate <- weighted.mean(m[, 1], weights)
    se <- sqrt(1 / sum(weights))
    z <- estimate / se
    q <- sum(weights * (m[, 1] - estimate)^2)
    df <- nrow(m) - 1L
    i2 <- if (q <= df) 0 else (q - df) / q
    row <- quant[i, ]
    c(estimate = check(row, "estimate", estimate),
      lower = check(row, "lower", estimate - qnorm(0.975) * se),
      upper = check(row, "upper", estimate + qnorm(0.975) * se),
      se = check(row, "se", se),
      statistic = check(row, "statistic", z),
      p = check(row, "p", 2 * pnorm(-abs(z))),
      q = check(row, "q", q),
      q_p = check(row, "q_p", pchisq(q, df, lower.tail = FALSE)),
      i_squared = check(row, "i_squared", i2))
}

summarize <- function(tab, fn) {
    errors <- do.call(rbind, lapply(seq_len(nrow(tab)), fn))
    fields <- colnames(errors)
    categorical <- paste(sort(unique(tab$status)), collapse = ",")
    data.frame(result = "PASS", method = tab$method[1], groups = nrow(tab),
               strata = sum(as.integer(tab$eligible)), random_groups = sum(startsWith(tab$gene, "random")),
               observed_statuses = categorical, field = fields,
               error_metric = ifelse(fields %in% c("p", "q_p", "asymptotic_p", "corrected_p"),
                                     "relative", ifelse(tab$method[1] == "EXACT_CMH" &
                                     fields %in% c("estimate", "lower", "upper"), "odds_or_reciprocal",
                                     "absolute_over_max_1_abs_reference")),
               max_error = unname(apply(errors, 2, max)), seed = seed, r_version = as.character(getRversion()))
}
summary <- rbind(summarize(bin, check_binary), summarize(quant, check_quantitative))
write_tsv(summary, file.path(root, "summary.tsv"))
cat("PASS", nrow(bin), "exact CMH comparisons and", nrow(quant), "IVW comparisons.",
    sum(summary$groups), "numeric field checks.\n")
