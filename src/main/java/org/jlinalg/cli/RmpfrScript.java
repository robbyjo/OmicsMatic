/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

/** Rmpfr 0.9-4, including the stable positive chi-square recurrence. */
final class RmpfrScript {
    private RmpfrScript() { }
    static final String CODE = """
            options(warn=2)
            a <- commandArgs(trailingOnly=TRUE)
            if (!requireNamespace("Rmpfr", quietly=TRUE) ||
                packageDescription("Rmpfr")$Version != "0.9-4") quit(status=3L)
            suppressPackageStartupMessages(library(Rmpfr))
            bits <- as.integer(a[1])
            digits <- as.integer(a[2])
            combine <- a[3] == "cauchy"
            M <- function(x) mpfr(x, bits)
            one <- M(1)
            half <- one/2
            PI <- Const("pi", bits)
            fmt <- function(x) formatMpfr(x, digits=digits, trim=TRUE, scientific=TRUE, showNeg0=FALSE)
            # Q(df/2,x/2) by positive recurrence from Q(1/2,t) or Q(1,t).
            upper <- function(x, df) {
                t <- x/2
                if (df %% 2L) {
                    q <- erfc(sqrt(t))
                    shape <- half
                    term <- 2*sqrt(t/PI)*exp(-t)
                } else {
                    q <- exp(-t)
                    shape <- one
                    term <- t*q
                }
                while (shape < df/2) {
                    q <- q+term
                    shape <- shape+1
                    term <- term*t/shape
                }
                q
            }
            component <- function(kind, value, aux) {
                v <- M(value)
                if (!is.finite(v) || (v == 0 && grepl("[1-9]", sub("[eE].*", "", value))))
                    stop("statistic outside MPFR range")
                if (kind == "p") return(v)
                if (kind == "chisq") return(upper(v, as.integer(aux)))
                if (kind == "wald") {
                    se <- M(aux)
                    if (!is.finite(se) || se <= 0) stop("invalid standard error")
                    v <- v/se
                }
                erfc(abs(v)/sqrt(M(2)))
            }
            emit <- function(con, i, p) {
                if (!is.finite(p) || p <= 0 || p > 1 || getPrec(p) != bits)
                    stop("P outside MPFR range or precision mismatch at row ", i)
                cat(i, fmt(p), fmt(-log10(p)), sep="\\t", file=con)
                cat("\\n", file=con)
            }
            main <- function() {
                x <- read.delim("terms.tsv", colClasses="character", header=FALSE,
                                quote="", na.strings=NULL, comment.char="")
                out <- file("tails.tsv","w")
                on.exit(close(out))
                if (combine) {
                    groups <- file("groups.tsv","w")
                    on.exit(close(groups), add=TRUE)
                    n <- max(as.integer(x[[1]]))
                    sums <- vector("list",n)
                    counts <- integer(n)
                }
                for (i in seq_len(nrow(x))) {
                    p <- component(x[i,2],x[i,3],x[i,4])
                    if (p == one && grepl("[1-9]", sub("[eE].*", "", x[i,3])))
                        stop("P rounded to 1 at row ",i,". Increase precision or check the source statistic")
                    emit(out,i,p)
                    if (combine) {
                        if (p == one) stop("Cauchy endpoint at row ",i)
                        # Avoid subtracting small positive tail probabilities from 1/2.
                        cot <- if (p == half) M(0) else if (p < half) one/tan(PI*p) else -one/tan(PI*(one-p))
                        k <- as.integer(x[i,1])
                        sums[[k]] <- if (counts[k]) sums[[k]]+cot else cot
                        counts[k] <- counts[k]+1L
                    }
                }
                if (combine) for (k in seq_len(n)) {
                    z <- sums[[k]]/counts[k]
                    if (!is.finite(z)) stop("Nonfinite Cauchy statistic in group ",k)
                    p <- if (z == 0) half else if (z > 0) atan(one/z)/PI else one-atan(-one/z)/PI
                    if (p == one) stop("Cauchy result rounded to 1 in group ",k)
                    emit(groups,k,p)
                }
            }
            main()
            writeLines(c(R.version.string,packageDescription("Rmpfr")$Version,as.character(mpfrVersion()),
                         packageDescription("gmp")$Version), "versions.txt")
            """;
}
