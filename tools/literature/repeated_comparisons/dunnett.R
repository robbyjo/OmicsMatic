# SPDX-License-Identifier: GPL-3.0-or-later
# Two-sided single-step Dunnett reference with a common residual scale,
# independent equal-sized groups and one shared control. Base R only.
# Rscript --vanilla dunnett.R input.tsv expected.tsv

# Orthogonal-polynomial Jacobi matrices give rules for a standard normal
# and uniform probability on [-1,1]. Cache the rules across all designs.
quadrature <- local({
    cache <- new.env(parent=emptyenv())
    function(n, normal) {
        key <- paste(n, normal)
        if (!is.null(cache[[key]])) return(cache[[key]])
        i <- seq_len(n-1L)
        off <- if (normal) sqrt(i) else i/sqrt(4*i^2-1)
        j <- matrix(0, n, n)
        j[cbind(i+1L, i)] <- off
        eig <- eigen(j+t(j), symmetric=TRUE)
        w <- eig$vectors[1, ]^2
        stopifnot(abs(sum(w)-1) < 1e-12)
        cache[[key]] <- list(nodes=eig$values, weights=w)
    }
})

estimate <- function(m, df, t, alpha, n) {
    normal <- quadrature(n, TRUE)
    uniform <- quadrature(n, FALSE)
    # R = sqrt(chi-square(df)). Its omitted mass beyond sqrt(df)+12
    # is negligible. Integrating in R avoids a square root at the origin.
    upper <- sqrt(df)+12
    r <- upper*(1+uniform$nodes)/2
    wr <- upper*uniform$weights*2*r*dchisq(r^2, df)
    if (abs(sum(wr)-1) > 1e-11) return(NULL)

    # For control Z and independent N(0,1) variables X_i, the t statistics
    # are (X_i - Z) / (sqrt(2)*R/sqrt(df)). Condition on both Z and R.
    # The conditional exceedance probability is even in the control.
    positive <- normal$nodes > 0
    z <- rep(normal$nodes[positive], each=n)
    weight <- as.vector(outer(wr, 2*normal$weights[positive]))
    scale <- rep(r*sqrt(2/df), times=sum(positive))
    tail <- function(q) {
        width <- q*scale
        outside <- pmin(1, pnorm(z-width)+pnorm(-z-width))
        sum(weight*(-expm1(m*log1p(-outside))))
    }
    bound <- qt(alpha/(2*m), df, lower.tail=FALSE)
    root <- uniroot(function(q) tail(q)-alpha, c(0, 1.01*bound),
                    tol=1e-12, check.conv=TRUE)
    if (!is.finite(root$root) || abs(root$f.root) > 1e-10) return(NULL)
    list(p=vapply(t, tail, numeric(1)), critical=root$root)
}

reference <- function(m, df, t, alpha) {
    single <- 2*pt(-abs(t), df)
    if (m == 1) return(list(p=single, critical=qt(alpha/2, df, lower.tail=FALSE)))
    previous <- NULL
    for (n in c(64L, 96L, 144L, 216L, 324L)) {
        current <- estimate(m, df, abs(t), alpha, n)
        if (is.null(current)) next
        if (!is.null(previous) &&
            max(abs(previous$p-current$p)) < 1e-9 &&
            abs(previous$critical-current$critical) < 1e-9 &&
            all(current$p >= single-1e-10, current$p <= pmin(1, m*single)+1e-10)) {
            current$p <- pmin(1, pmax(0, current$p))
            return(current)
        }
        previous <- current
    }
    stop(sprintf("Quadrature failed to converge for m=%d, df=%d, alpha=%g", m, df, alpha))
}

dunnett <- function(d) {
    stopifnot(identical(names(d), c("m", "df", "t", "alpha")), nrow(d) > 0,
              all(is.finite(as.matrix(d))), all(d$m >= 1, d$m == floor(d$m)),
              all(d$df >= 1, d$df == floor(d$df)), all(d$alpha > 0, d$alpha < 1))
    d$p <- NA_real_
    d$critical <- NA_real_
    for (i in split(seq_len(nrow(d)), interaction(d$m, d$df, d$alpha, drop=TRUE))) {
        first <- i[1]
        answer <- reference(d$m[first], d$df[first], d$t[i], d$alpha[first])
        d$p[i] <- answer$p
        d$critical[i] <- answer$critical
    }
    stopifnot(all(is.finite(d$p)), all(is.finite(d$critical)))
    d
}

main <- function(args) {
    if (length(args) != 2L || file.exists(args[2]))
        stop("Supply an input TSV and a new output path")
    d <- read.delim(args[1], check.names=FALSE, colClasses="numeric")
    result <- dunnett(d)
    # write.table ordinarily rounds numeric fields at 15 significant digits.
    formatted <- lapply(result, function(x) sprintf("%.17g", x))
    write.table(as.data.frame(formatted), args[2], quote=FALSE, sep="\t", row.names=FALSE)
}

if (sys.nframe() == 0L) main(commandArgs(trailingOnly=TRUE))
