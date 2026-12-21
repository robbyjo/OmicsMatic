# Independent check of P144 expression statistics on the synthetic Methods fixture.
options(warn=2, OutDec=".")
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 2L) stop("Usage: compare.R EXAMPLES_DIR PRODUCT_DIR")
read_tsv <- function(dir, file) {
    d <- read.delim(file.path(dir, file), colClasses="character", check.names=FALSE,
                    na.strings=character(), fill=FALSE, blank.lines.skip=FALSE)
    stopifnot(nrow(d) > 0, !anyDuplicated(names(d)))
    d
}
numeric_values <- function(s) {
    s[s == "NA"] <- NA_character_
    x <- as.numeric(s)
    if (any(is.nan(x)) || any(is.na(x) != is.na(s))) stop("Invalid number in TSV")
    x
}

cells <- read_tsv(args[2], "cells.tsv")
stopifnot(identical(names(cells), c("barcode", "features", "mitochondrial_percent",
    "depth", "ref", "alt", "other", "h1227", "h9369", "h1230", "h1233", "status")))
cells <- cells[cells$status == "PASS", ]
expr <- read_tsv(args[1], "expression.tsv")
stopifnot(nrow(cells) > 0, !anyDuplicated(cells$barcode), names(expr)[1] == "gene",
          !anyDuplicated(expr$gene), all(cells$barcode %in% names(expr)[-1]))
d <- as.data.frame(lapply(cells[c("h1227", "h9369", "h1230", "h1233")], numeric_values))
x <- d$h1227
stopifnot(all(is.finite(x)), all(x >= 0 & x <= 1))
mat <- matrix(numeric_values(unlist(expr[cells$barcode], use.names=FALSE)), nrow=nrow(expr))
stopifnot(all(is.finite(mat)), all(mat >= 0))

correlation <- function(y, side, minimum) {
    keep <- y > 0 & side
    n <- sum(keep)
    rho <- NA_real_
    if (n < minimum) {
        status <- "LOW_N"
    } else if (length(unique(x[keep])) == 1 || length(unique(y[keep])) == 1) {
        status <- "CONSTANT"
    } else {
        rho <- cor(x[keep], y[keep], method="spearman")
        if (abs(rho) > 1 - 1e-14 && all(rank(x[keep]) == rank(sign(rho)*y[keep])))
            rho <- sign(rho)
        status <- if (abs(rho) == 1) "PERFECT" else "OK"
    }
    data.frame(n=n, rho=rho, z=atanh(rho), status=status)
}

adjust <- function(y) {
    # Include zero expression. The synthetic fixture has a full-rank model and residual df.
    fit <- lm(y ~ h1227 + h9369 + h1230 + h1233, data=d, na.action=na.omit)
    stopifnot(fit$rank == 5L, df.residual(fit) > 0)
    v <- coef(summary(fit))["h1227", ]
    p <- v[4]
    data.frame(n=nobs(fit), beta=v[1], se=v[2], p=if (p == 0) NA_real_ else p,
               status=if (p == 0) "P_UNDERFLOW" else "OK", row.names=NULL)
}

genes <- expr$gene
bind_genes <- function(fn) do.call(rbind, lapply(seq_along(genes), function(i) {
    data.frame(gene=genes[i], fn(mat[i, ]), row.names=NULL)
}))
a <- bind_genes(function(y) correlation(y, TRUE, 51))
a <- a[order(is.na(a$z), ifelse(is.na(a$z), 0, -a$z), a$gene, method="radix"), ]
t <- bind_genes(function(y) do.call(rbind, lapply((1:9)/10, function(cut) {
    lo <- correlation(y, x < cut, 100)
    hi <- correlation(y, x > cut, 100)
    delta <- abs(hi$z - lo$z)
    names(lo) <- paste0("lower_", names(lo))
    names(hi) <- paste0("upper_", names(hi))
    data.frame(threshold=cut, lo, hi, abs_delta_z=if (is.nan(delta)) NA_real_ else delta)
})))
m <- bind_genes(adjust)

numeric_fields <- 0L
max_abs_error <- 0
check <- function(file, expected) {
    actual <- read_tsv(args[2], file)
    if (!identical(names(actual), names(expected)) || nrow(actual) != nrow(expected))
        stop(file, " table dimensions or header differ")
    for (key in names(expected)) {
        observed <- actual[[key]]
        ref <- expected[[key]]
        if (!is.numeric(ref)) {
            if (!identical(observed, ref)) stop(file, " order or status differs in ", key)
            next
        }
        val <- numeric_values(observed)
        finite <- is.finite(ref)
        if (!identical(val[!finite], as.numeric(ref[!finite])) || !all(is.finite(val[finite])))
            stop(file, " NA or infinity mismatch in ", key)
        delta <- abs(val[finite] - ref[finite])
        tolerance <- if (key %in% c("n", "lower_n", "upper_n")) 0 else 1e-10
        if (any(delta > tolerance)) stop(file, " value mismatch in ", key)
        numeric_fields <<- numeric_fields + length(delta)
        max_abs_error <<- max(max_abs_error, delta)
    }
}
check("associations.tsv", a)
check("thresholds.tsv", t)
check("adjusted.tsv", m)
cat(sprintf('{"numeric_fields":%d,"max_abs_error":%.17g,"genes":%d}\n',
            numeric_fields, max_abs_error, length(genes)))
