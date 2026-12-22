#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent numerical check for the synthetic REGENIE 4.1.3 runs. Base R only.
# Rscript --vanilla check.R FIXTURE_DIR LOCO_FILE RUN_DIR

options(warn = 2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Use check.R FIXTURE_DIR LOCO_FILE RUN_DIR")
fixture <- function(name, header = FALSE)
    read.table(file.path(args[1], name), header = header, check.names = FALSE)

fam <- fixture("example_3chr.fam")
bim <- fixture("example_3chr.bim")
n <- nrow(fam)
m <- nrow(bim)
keys <- paste(fam$V1, fam$V2, sep = "_")
align <- function(filename) {
    data <- fixture(filename, TRUE)
    ids <- paste(data$FID, data$IID, sep = "_")
    stopifnot(!anyDuplicated(ids), all(keys %in% ids))
    data[match(keys, ids), ]
}
y <- align("phenotype_bin.txt")$Y1
X <- model.matrix(~ V1 + V2 + V3, align("covariates.txt"))
loco <- read.table(args[2], header = TRUE, check.names = FALSE, row.names = 1)
stopifnot(n == 500, m == 500, !anyDuplicated(keys), !anyDuplicated(bim$V2),
          all(y %in% 0:1), sum(y) == 121, nrow(X) == n, qr(X)$rank == 4,
          !anyDuplicated(names(loco)), all(keys %in% names(loco)),
          all(bim$V1 %in% rownames(loco)))

# One column per marker. Decode little-endian bit pairs as BIM A1 counts.
stride <- ceiling(n / 4)
bed <- readBin(file.path(args[1], "example_3chr.bed"), "raw", 4 + stride*m)
stopifnot(length(bed) == 3 + stride*m, all(as.integer(bed[1:3]) == c(108, 27, 1)))
bits <- matrix(as.integer(rawToBits(bed[-(1:3)])), nrow = 2)
g <- matrix(c(2, NA, 1, 0)[1 + bits[1, ] + 2*bits[2, ]], ncol = m)[seq_len(n), ]
observed <- colSums(!is.na(g))
freq <- colMeans(g, na.rm = TRUE) / 2
mac <- pmin(colSums(g, na.rm = TRUE), 2*observed - colSums(g, na.rm = TRUE))
stopifnot(all(mac >= 1))
g[is.na(g)] <- 2*freq[col(g)[is.na(g)]]

# Maximize the Jeffreys-penalized likelihood independently. The start length
# determines the free coefficients. Fixed terms still enter the determinant.
penalized <- function(design, response, offset, start) {
    active <- design[, seq_along(start), drop = FALSE]
    evaluate <- function(b) {
        eta <- offset + drop(active %*% b)
        w <- dlogis(eta)
        info <- crossprod(design, design*w)
        loglik <- sum(plogis((2*response-1)*eta, log.p = TRUE))
        list(value = loglik + as.numeric(determinant(info)$modulus)/2,
             eta = eta, info = info, w = w)
    }
    objective <- function(b) -evaluate(b)$value
    gradient <- function(b) {
        fit <- evaluate(b)
        h <- fit$w * rowSums((design %*% solve(fit$info)) * design)
        p <- plogis(fit$eta)
        -drop(crossprod(active, response - p + h*(0.5 - p)))
    }
    b <- start
    if (length(start) == 1L) {
        b <- optimize(objective, c(-10, 10), tol = 1e-12)$minimum
        stopifnot(abs(b) < 9.99)
    } else if (length(start)) {
        fit <- optim(start, objective, gradient, method = "BFGS",
                     control = list(reltol = 1e-14, maxit = 500))
        stopifnot(fit$convergence == 0)
        b <- fit$par
    }
    if (length(b)) {
        # A numerical Hessian refines the maximizer after likelihood changes
        # round to zero. Verify the resulting stationary point.
        b <- b - drop(solve(optimHess(b, objective, gradient), gradient(b)))
        stopifnot(max(abs(gradient(b))) < 1e-7)
    }
    fit <- evaluate(b)
    list(beta = b, eta = fit$eta, value = fit$value, se = sqrt(tail(diag(solve(fit$info)), 1)))
}

logp <- function(chi) -pchisq(chi, 1, lower.tail = FALSE, log.p = TRUE)/log(10)
lrt <- function(alt, null) {
    chi <- 2*(alt$value - null$value)
    stopifnot(chi > 0)
    c(tail(alt$beta, 1), alt$se, chi, logp(chi))
}
fields <- c("BETA", "SE", "CHISQ", "LOG10P")
score <- full <- rare <- matrix(NA_real_, m, 4, dimnames = list(bim$V2, fields))
carriers <- logical(m)
for (chr in unique(bim$V1)) {
    j <- which(bim$V1 == chr)
    offset <- as.numeric(loco[as.character(chr), keys])
    null <- glm.fit(X, y, offset = offset, family = binomial(), control = glm.control(epsilon = 1e-13))
    stopifnot(null$converged)
    p <- null$fitted.values
    w <- p*(1-p)
    residual <- lm.wfit(X, g[, j], w)$residuals
    U <- drop(crossprod(y-p, residual))
    I <- colSums(w*residual^2)
    chi <- U^2/I
    score[j, ] <- cbind(U/I, 1/sqrt(I), chi, logp(chi))
    full[j, ] <- rare[j, ] <- score[j, ]

    # Full test. Constrain the final coefficient to zero for the null.
    for (i in j[logp(chi) > -log10(0.05)]) {
        design <- cbind(X, g[, i])
        reduced <- penalized(design, y, offset, null$coefficients)
        alternative <- penalized(design, y, offset, c(reduced$beta, 0))
        full[i, ] <- lrt(alternative, reduced)
    }

    # Approximate test. Hold penalized covariate logits fixed, and fit
    # only the residual marker. For sparse MAC < 50, subset to carriers.
    fixed <- penalized(X, y, offset, null$coefficients)$eta
    for (k in which(logp(chi) > -log10(0.5))) {
        i <- j[k]
        minor <- if (freq[i] > 0.5) 2-g[, i] else g[, i]
        carriers[i] <- mac[i] < 50 && sum(minor > 0) <= n/2
        use <- if (carriers[i]) which(minor > 0) else seq_len(n)
        marker <- residual[use, k, drop = FALSE]
        reduced <- penalized(marker, y[use], fixed[use], numeric())
        alternative <- penalized(marker, y[use], fixed[use], 0)
        rare[i, ] <- lrt(alternative, reduced)
    }
}

# Compare only after every fit is complete. The Java results cannot set
# initial values, select markers for correction, or alter sample alignment.
check <- function(name, expected, selected, label) {
    path <- file.path(args[3], paste0("4.1.3-", name), "results.tsv")
    r <- read.delim(path, check.names = FALSE, quote = "", comment.char = "")
    stopifnot(nrow(r) == m, identical(r$ID, bim$V2), all(r$CHROM == bim$V1),
              all(r$GENPOS == bim$V4), all(r$ALLELE0 == bim$V6), all(r$ALLELE1 == bim$V5),
              all(r$N == observed), all(abs(r$A1FREQ - freq) < 1e-12), all(r$TEST == "ADD"),
              identical(r$CORRECTION, ifelse(selected, label, "SCORE")))
    delta <- abs(as.matrix(r[, fields]) - expected)
    stopifnot(all(is.finite(delta)), max(abs(r$SCORE_LOG10P - score[, "LOG10P"])) < 1e-8)
    if (max(delta) > 1e-7) {
        ij <- which(delta == max(delta), arr.ind = TRUE)[1, ]
        stop(name, " mismatch at ", r$ID[ij[1]], " ", fields[ij[2]], " error ", max(delta))
    }
    delta
}
fullMask <- score[, "LOG10P"] > -log10(.05)
rareMask <- score[, "LOG10P"] > -log10(.5)
stopifnot(sum(fullMask) == 22, sum(rareMask) == 245, sum(carriers) == 4)
a <- check("score", score, rep(FALSE, m), "SCORE")
b <- check("full", full, unname(fullMask), "FIRTH")
d <- check("rare", rare, unname(rareMask), "FIRTH_APPROX")
cat(sprintf("4.1.3 max absolute errors score[500]=%.3g full[22]=%.3g approx[245]=%.3g residual[241]=%.3g carriers[4]=%.3g\n",
            max(a), max(b[fullMask, ]), max(d[rareMask, ]), max(d[rareMask & !carriers, ]), max(d[carriers, ])))
