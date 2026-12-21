# SPDX-License-Identifier: GPL-3.0-or-later
# Independent verification of complete, finite PEER grid controls using base R.
options(warn = 2, OutDec = ".")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 5L)
    stop("Usage: compare.R INPUT_DIR PRODUCT_DIR none|bh ALPHA genes|pairs")
input <- args[1]
product <- args[2]
correction <- args[3]
alpha <- as.numeric(args[4])
unit <- args[5]
stopifnot(correction %in% c("none", "bh"), is.finite(alpha), alpha >= 0, alpha <= 1,
          unit %in% c("genes", "pairs"))

read_tsv <- function(folder, name) {
    x <- read.delim(file.path(folder, name), header = TRUE, colClasses = "character",
                    check.names = FALSE, row.names = NULL, na.strings = character(),
                    comment.char = "", fill = FALSE, blank.lines.skip = FALSE)
    stopifnot(nrow(x) > 0L, ncol(x) > 0L, !anyNA(x), all(nzchar(names(x))),
              !anyDuplicated(names(x)))
    x
}
numbers <- function(x) {
    v <- as.numeric(x)
    stopifnot(all(is.finite(v)))
    v
}
counts <- function(x) {
    v <- numbers(x)
    stopifnot(all(v >= 0), all(v == floor(v)), all(v <= .Machine$integer.max))
    as.integer(v)
}
values <- function(x) {
    m <- as.matrix(x)
    matrix(numbers(m), nrow = nrow(x), ncol = ncol(x))
}
unique_ids <- function(v) {
    stopifnot(all(nzchar(v)), !anyDuplicated(v))
    v
}

expr <- read_tsv(input, "expression.tsv")
geno <- read_tsv(input, "genotypes.tsv")
pairs <- read_tsv(input, "pairs.tsv")
stopifnot(names(expr)[1] == "feature_id", names(geno)[1] == "variant_id",
          ncol(expr) > 1L, identical(names(pairs), c("gene_id", "variant_id")),
          !anyDuplicated(pairs))
samples <- unique_ids(names(expr)[-1L])
stopifnot(identical(names(geno)[-1L], samples))
gi <- match(pairs$gene_id, unique_ids(expr$feature_id))
vi <- match(pairs$variant_id, unique_ids(geno$variant_id))
stopifnot(!anyNA(gi), !anyNA(vi))
expression <- values(expr[-1L])
dosage <- values(geno[-1L])

sample_matrix <- function(folder, name) {
    x <- read_tsv(folder, name)
    stopifnot(names(x)[1] == "sample_id", identical(x$sample_id, samples))
    m <- values(x[-1L])
    colnames(m) <- names(x)[-1L]
    m
}
covariates <- if (file.exists(file.path(input, "covariates.tsv"))) {
    sample_matrix(input, "covariates.tsv")
} else {
    matrix(numeric(), nrow = length(samples), ncol = 0L)
}
factors <- sample_matrix(product, "factors.tsv")
if (ncol(factors) > 0L)
    stopifnot(identical(colnames(factors), paste0("PEER", seq_len(ncol(factors)))))

tests <- read_tsv(product, "tests.tsv")
curve <- read_tsv(product, "curve.tsv")
stopifnot(identical(names(tests), c("factors", "gene_id", "variant_id", "df", "beta",
                                  "se", "p", "adjusted", "status")),
          all(tests$status == "OK"), all(c("group", "factors", "discoveries") %in% names(curve)),
          all(nzchar(curve$group)), length(unique(curve$group)) == 1L)
grid <- counts(curve$factors)
stopifnot(all(diff(grid) > 0L), max(grid) <= ncol(factors),
          nrow(tests) == length(grid) * nrow(pairs),
          identical(counts(tests$factors), rep(grid, each = nrow(pairs))),
          identical(tests$gene_id, rep(pairs$gene_id, times = length(grid))),
          identical(tests$variant_id, rep(pairs$variant_id, times = length(grid))))
df <- counts(tests$df)
actual <- values(tests[c("beta", "se", "p", "adjusted")])
stopifnot(all(actual[, 2L] > 0), all(actual[, 3:4] > 0), all(actual[, 3:4] <= 1))

# Include the intercept in every model. Each prefix is fitted independently from
# the original matrices, with every listed pair belonging to its testing family.
max_abs <- max_logp <- 0
discoveries <- integer(length(grid))
for (g in seq_along(grid)) {
    k <- grid[g]
    design <- cbind(covariates, factors[, seq_len(k), drop = FALSE])
    expected_df <- length(samples) - ncol(design) - 2L
    rows <- (g - 1L) * nrow(pairs) + seq_len(nrow(pairs))
    stopifnot(expected_df > 0L, all(df[rows] == expected_df))
    expected <- matrix(NA_real_, nrow(pairs), 4L)
    for (j in seq_len(nrow(pairs))) {
        y <- expression[gi[j], ]
        x <- dosage[vi[j], ]
        fit <- if (ncol(design)) lm(y ~ design + x) else lm(y ~ x)
        stopifnot(df.residual(fit) == expected_df)
        expected[j, 1:3] <- coef(summary(fit))["x", c(1L, 2L, 4L)]
    }
    expected[, 4L] <- if (correction == "bh") p.adjust(expected[, 3L], method = "BH") else expected[, 3L]
    stopifnot(all(is.finite(expected)), all(expected[, 3:4] > 0))
    observed <- actual[rows, , drop = FALSE]
    abs_err <- max(abs(observed - expected))
    logp_err <- max(abs(log(observed[, 3:4]) - log(expected[, 3:4])))
    if (abs_err > 1e-8 || logp_err > 1e-8)
        stop(sprintf("Factor count %d has max absolute error %.17g and max log P error %.17g",
                     k, abs_err, logp_err))
    max_abs <- max(max_abs, abs_err)
    max_logp <- max(max_logp, logp_err)
    hit <- expected[, 4L] <= alpha
    stopifnot(identical(hit, observed[, 4L] <= alpha))
    discoveries[g] <- if (unit == "genes") length(unique(pairs$gene_id[hit])) else sum(hit)
}
stopifnot(identical(discoveries, counts(curve$discoveries)))

# Numeric errors cover beta, SE, raw P and adjusted P. Counts and df must agree exactly.
cat(sprintf(paste0('{"tests":%d,"numeric_fields":%d,"max_abs_error":%.17g,',
                   '"max_logp_error":%.17g,"discoveries":[%s]}\n'),
            nrow(tests), length(actual), max_abs, max_logp, paste(discoveries, collapse = ",")))
