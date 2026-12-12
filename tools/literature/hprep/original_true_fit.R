# Compare the source stage-2 regression functions on the original physical chromosome
# against the unchanged top-level script's single-chromosome results.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 8L)
suppressPackageStartupMessages(library(VGAM))
suppressPackageStartupMessages(library(MASS))
suppressPackageStartupMessages(library(data.table))
env <- new.env(parent = globalenv())
models <- c("pospoisson_regression", "negbinom_regression")
for (expr in parse(args[1])) {
    if (is.call(expr) && length(expr) == 3L && identical(expr[[1L]], as.name("<-")) &&
        is.name(expr[[2L]]) && as.character(expr[[2L]]) %in% models) eval(expr, envir = env)
}
fit <- get(paste0(args[7], "_regression"), envir = env, inherits = FALSE)
norm <- fread(args[4], data.table = FALSE)
criteria <- fread(args[5], data.table = FALSE)
cursor <- 0L
worst_expected <- 0
worst_normalized <- 0
for (s in seq_len(2L)) {
    rows <- fread(args[s + 1L], data.table = FALSE)
    rows <- rows[rows$dist > 1 & rows$count != 0, ]
    rows$chr <- args[6]
    original <- fit(rows)
    block <- norm[seq_len(nrow(rows)) + cursor, ]
    stopifnot(identical(as.numeric(rows$bin1_mid), as.numeric(block$Bin1)),
              identical(as.numeric(rows$bin2_mid), as.numeric(block$Bin2)),
              identical(as.numeric(rows$count), as.numeric(block$Obs_count)))
    delta_expected <- max(abs(original$mm$expected - block$Exp_count))
    delta_norm <- max(abs(log2(1 + rows$count / original$mm$expected) - block$Normalized_count))
    stopifnot(delta_expected < 1e-8, delta_norm < 1e-11)
    reference <- original$criteria
    stopifnot(criteria$SET[s] == c("AND","XOR")[s],
              reference$AIC == criteria$AIC[s], reference$BIC == criteria$BIC[s])
    cursor <- cursor + nrow(rows)
    worst_expected <- max(worst_expected, delta_expected)
    worst_normalized <- max(worst_normalized, delta_norm)
}
stopifnot(cursor == nrow(norm))
write.table(data.frame(chromosome=args[6], rows=cursor, max_expected_abs_difference=worst_expected,
    max_normalized_abs_difference=worst_normalized, matching_stratum_AIC_BIC=2L),
    args[8], sep="\t", quote=FALSE, row.names=FALSE)
