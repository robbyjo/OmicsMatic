#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Run from the verifier's synthetic working directory with Rscript --vanilla check.R.
options(warn = 2)

fam <- read.table("rare.fam")
bim <- read.table("rare.bim", stringsAsFactors = FALSE)
n <- nrow(fam)
keys <- paste(fam$V1, fam$V2, sep = "_")
align <- function(path) {
    data <- read.table(path, header = TRUE)
    ids <- paste(data$FID, data$IID, sep = "_")
    stopifnot(!anyDuplicated(ids), all(keys %in% ids))
    data[match(keys, ids), ]
}
y <- align("phenotype_bin.txt")$Y1
X <- model.matrix(~ V1 + V2 + V3, align("covariates.txt"))
loco <- read.table("fit_1.loco", header = TRUE, check.names = FALSE, row.names = 1)
stopifnot(n == 500, !anyDuplicated(keys), !anyDuplicated(bim$V2),
          all(y %in% 0:1), sum(y) == 121, nrow(X) == n, qr(X)$rank == 4,
          !anyDuplicated(names(loco)), all(keys %in% names(loco)), "1" %in% rownames(loco))
offset <- as.numeric(loco["1", keys])
stopifnot(all(is.finite(offset)))

# Build the two max masks directly from PLINK A1 calls. The reference uses
# only these prespecified sites, independently of Java membership and estimates.
members <- list(Z.ZZ.singleton = "s", Z.ZZ.0.005 = c("s", "a", "d"))
m <- nrow(bim)
len <- 3 + m*ceiling(n/4)
bed <- readBin("rare.bed", "raw", len+1)
stopifnot(length(bed) == len, all(as.integer(bed[1:3]) == c(108, 27, 1)))
bits <- matrix(as.integer(rawToBits(bed[-(1:3)])), nrow = 2)
calls <- matrix(c(2, NA, 1, 0)[1 + bits[1, ] + 2*bits[2, ]], ncol = m)
g <- vapply(members, function(sites) {
    j <- match(sites, bim$V2)
    stopifnot(!anyNA(j), all(bim$V1[j] == 1))
    apply(calls[seq_len(n), j, drop = FALSE], 1, max)
}, numeric(n))
stopifnot(all(is.finite(g)), all(colSums(g) == c(1, 5)))

# Maximize the penalized log likelihood using base R BFGS with an analytic
# gradient. Include all columns in the determinant even for a constrained fit.
firth <- function(design, response, baseline, start) {
    free <- design[, seq_along(start), drop = FALSE]
    evaluate <- function(b) {
        eta <- baseline + drop(free %*% b)
        w <- dlogis(eta)
        info <- crossprod(design, design*w)
        loglik <- sum(plogis((2*response - 1)*eta, log.p = TRUE))
        penalty <- sum(log(diag(chol(info))))
        list(value = loglik + penalty, eta = eta, w = w, inverse = solve(info))
    }
    loss <- function(b) -evaluate(b)$value
    gradient <- function(b) {
        fit <- evaluate(b)
        h <- fit$w * rowSums((design %*% fit$inverse)*design)
        p <- plogis(fit$eta)
        -drop(crossprod(free, response - p + h*(.5 - p)))
    }
    b <- start
    if (length(b) == 1L) {
        b <- optimize(loss, c(-10, 10), tol = 1e-12)$minimum
        stopifnot(abs(b) < 9.99)
    } else if (length(b) > 1L) {
        fit <- optim(b, loss, gradient, method = "BFGS", control = list(reltol = 1e-14, maxit = 500))
        stopifnot(fit$convergence == 0)
        b <- fit$par
    }
    if (length(b)) {
        # Refine the stationary point when loss changes fall below rounding.
        H <- optimHess(b, loss, gradient)
        stopifnot(all(diag(chol(H)) > 0))
        b <- b - drop(solve(H, gradient(b)))
        stopifnot(max(abs(gradient(b))) < 1e-7)
    }
    fit <- evaluate(b)
    list(beta = b, eta = fit$eta, value = fit$value, se = sqrt(tail(diag(fit$inverse), 1)))
}

logp <- function(chi) -pchisq(chi, 1, lower.tail = FALSE, log.p = TRUE)/log(10)
lrt <- function(alt, null, score, back = FALSE) {
    beta <- unname(tail(alt$beta, 1))
    chi <- 2*(alt$value - null$value)
    stopifnot(chi > 0)
    se <- if (back) abs(beta)/sqrt(chi) else alt$se
    c(BETA = beta, SE = unname(se), CHISQ = chi, LOG10P = logp(chi), SCORE_LOG10P = score)
}

null <- glm.fit(X, y, family = binomial(), offset = offset, control = glm.control(epsilon = 1e-13))
stopifnot(null$converged)
p <- null$fitted.values
w <- p*(1-p)
fixed <- firth(X, y, offset, null$coefficients)$eta
expected <- lapply(seq_along(members), function(j) {
    marker <- g[, j]
    residual <- lm.wfit(X, marker, w)$residuals
    score <- logp(sum(residual*(y-p))^2/sum(w*residual^2))
    stopifnot(score > -log10(.99))
    design <- cbind(X, marker)
    reduced <- firth(design, y, offset, null$coefficients)
    full <- firth(design, y, offset, c(reduced$beta, 0))
    approximate <- function(indices) {
        one <- matrix(residual[indices], ncol = 1)
        ref <- firth(one, y[indices], fixed[indices], numeric())
        alt <- firth(one, y[indices], fixed[indices], 0)
        lrt(alt, ref, score)
    }
    rbind(full = lrt(full, reduced, score), fast = approximate(which(marker > 0)),
          all = approximate(seq_len(n)), back = lrt(full, reduced, score, TRUE))
})

# Read the Java tables only after all independent fits have converged.
errors <- do.call(rbind, lapply(rownames(expected[[1]]), function(mode) {
    folder <- paste0("java-", mode)
    scores <- read.delim(file.path(folder, "results.tsv"), check.names = FALSE)
    sites <- read.delim(file.path(folder, "membership.tsv"), stringsAsFactors = FALSE)
    method <- if (mode %in% c("full", "back")) "FIRTH" else "FIRTH_APPROX"
    do.call(rbind, lapply(seq_along(members), function(j) {
        id <- names(members)[j]
        observed <- scores[scores$ID == id, ]
        stopifnot(nrow(observed) == 1, observed$CORRECTION == method, observed$N == n,
                  observed$TEST == "ADD", observed$CHROM == 1,
                  identical(sort(sites$VARIANT[sites$ID == id]), sort(members[[j]])))
        reference <- expected[[j]][mode, ]
        delta <- abs(as.numeric(observed[1, names(reference)]) - reference)
        if (any(!is.finite(delta)) || max(delta) > 1e-7)
            stop(mode, " ", id, " mismatch in ", names(delta)[which.max(delta)], " error ", max(delta))
        delta
    }))
}))
stopifnot(nrow(errors) == 8, ncol(errors) == 5)
cat(paste(c(nrow(errors), sprintf("%.8g", apply(errors, 2, max))), collapse = "\t"), "\n", sep = "")
