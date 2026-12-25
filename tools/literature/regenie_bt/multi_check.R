#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R oracle for the synthetic two-outcome REGENIE 4.1.3 cases.
# Rscript --vanilla multi_check.R REF_CASE_DIR JAVA_RESULT_DIR
options(warn = 2)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Use multi_check.R REF_CASE_DIR JAVA_RESULT_DIR")
scenario <- basename(normalizePath(args[1], mustWork = TRUE))
stopifnot(scenario %in% c("full", "strict", "per_trait", "masked", "firth", "approx", "carriers"))
strict <- scenario == "strict"
first <- scenario == "masked"
minMac <- if (first) 50 else 1
approximate <- scenario %in% c("approx", "carriers")
cutoff <- switch(scenario, firth = 0.05, approx = 0.05, carriers = 0.5, 0)
traits <- c("Y1", "Y2")
fields <- c("BETA", "SE", "CHISQ", "LOG10P")
fixture <- function(file, header = FALSE, ...)
    read.table(file.path(args[1], file), header = header, check.names = FALSE,
               quote = "", comment.char = "", ...)

fam <- fixture("example_3chr.fam")
bim <- fixture("example_3chr.bim")
n <- nrow(fam)
m <- nrow(bim)
keys <- paste(fam$V1, fam$V2, sep = "_")
stopifnot(n == 500, m == 500, !anyDuplicated(keys), !anyDuplicated(bim$V2))
align <- function(file, columns) {
    d <- fixture(file, TRUE)
    ids <- paste(d$FID, d$IID, sep = "_")
    stopifnot(!anyDuplicated(ids), all(keys %in% ids))
    as.matrix(d[match(keys, ids), columns, drop = FALSE])
}
Y <- align("phenotype_bin.txt", traits)
X <- cbind(intercept = 1, align("covariates.txt", c("V1", "V2", "V3")))
stopifnot(all(is.na(Y) | Y %in% 0:1))
selected <- complete.cases(X) & (if (strict) complete.cases(Y) else rowSums(!is.na(Y)) > 0)
stopifnot(any(selected))

# PLINK stores BIM A1 homozygotes as 00 and A2 homozygotes as 11.
# Keep the called matrix separate for the trait-specific counts and MAC filters.
stride <- ceiling(n / 4)
bed <- readBin(file.path(args[1], "example_3chr.bed"), "raw", 4 + stride*m)
stopifnot(length(bed) == 3 + stride*m, all(as.integer(bed[1:3]) == c(108, 27, 1)))
bits <- matrix(as.integer(rawToBits(bed[-(1:3)])), nrow = 2)
raw <- matrix(c(2, NA, 1, 0)[1 + bits[1, ] + 2*bits[2, ]], ncol = m)[seq_len(n), ]
if (first) raw <- 2 - raw
unionMean <- colMeans(raw[selected, , drop = FALSE], na.rm = TRUE)
stopifnot(all(is.finite(unionMean)))
g <- raw
g[is.na(g)] <- unionMean[col(g)[is.na(g)]]
flip <- unionMean > 1
g[, flip] <- 2 - g[, flip]
sparse <- colSums(g[selected, , drop = FALSE] != 0) <= n/2

# Maximize the Jeffreys-penalized likelihood as in check.R. Free parameters
# occupy the first columns. The determinant retains any constrained column.
penalized <- function(design, response, offset, start, omitted = NULL) {
    # REGENIE 4.1.3 masks the response but sets the information weight
    # to one on omitted union rows in its multi-column Firth routines.
    fixedInfo <- if (is.null(omitted)) 0 else crossprod(omitted)
    active <- design[, seq_along(start), drop = FALSE]
    evaluate <- function(b) {
        eta <- offset + drop(active %*% b)
        w <- dlogis(eta)
        info <- crossprod(design, design*w) + fixedInfo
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
        b <- b - drop(solve(optimHess(b, objective, gradient), gradient(b)))
        stopifnot(max(abs(gradient(b))) < 1e-7)
    }
    fit <- evaluate(b)
    list(beta = b, eta = fit$eta, value = fit$value, se = sqrt(tail(diag(solve(fit$info)), 1)))
}
logp <- function(chi) -pchisq(chi, 1, lower.tail = FALSE, log.p = TRUE)/log(10)

# Select all markers and correction branches before reading any Java estimates.
predictTrait <- function(trait) {
    eligible <- selected & !is.na(Y[, trait])
    inactive <- selected & !eligible
    y <- Y[eligible, trait]
    x <- X[eligible, , drop = FALSE]
    loco <- fixture(paste0(trait, ".loco"), TRUE, row.names = 1)
    stopifnot(qr(x)$rank == ncol(x), sum(y) >= 10, sum(y) < length(y),
              !anyDuplicated(names(loco)), all(keys[eligible] %in% names(loco)),
              all(bim$V1 %in% rownames(loco)))
    called <- raw[eligible, , drop = FALSE]
    observed <- colSums(!is.na(called))
    ac <- colSums(called, na.rm = TRUE)
    mac <- pmin(ac, 2*observed - ac)
    keep <- which(mac >= minMac)
    stopifnot(length(keep) > 0)
    values <- matrix(NA_real_, m, 4, dimnames = list(bim$V2, fields))
    score <- rep(NA_real_, m)
    method <- rep("SCORE", m)
    restricted <- 0L
    for (chr in unique(bim$V1)) {
        j <- keep[bim$V1[keep] == chr]
        if (!length(j)) next
        offset <- as.numeric(loco[as.character(chr), keys[eligible]])
        stopifnot(all(is.finite(offset)))
        null <- glm.fit(x, y, offset = offset, family = binomial(), control = glm.control(epsilon = 1e-13))
        stopifnot(null$converged)
        p <- null$fitted.values
        w <- p*(1-p)
        residual <- matrix(lm.wfit(x, g[eligible, j, drop = FALSE], w)$residuals, nrow = length(y))
        U <- drop(crossprod(y-p, residual))
        I <- colSums(w*residual^2)
        stopifnot(all(I > 1e-12))
        chi <- U^2/I
        score[j] <- logp(chi)
        values[j, ] <- cbind(U/I, 1/sqrt(I), chi, score[j])
        if (approximate) fixed <- penalized(x, y, offset, null$coefficients, X[inactive, , drop=FALSE])$eta
        for (k in which(score[j] > -log10(cutoff))) {
            i <- j[k]
            if (approximate) {
                use <- seq_along(y)
                if (scenario == "carriers" && sparse[i] && mac[i] < 50) {
                    restricted <- restricted + 1L
                    use <- which(g[eligible, i] > 1e-4)
                }
                marker <- residual[use, k, drop = FALSE]
                reduced <- penalized(marker, y[use], fixed[use], numeric())
                alternative <- penalized(marker, y[use], fixed[use], 0)
                method[i] <- "FIRTH_APPROX"
            } else {
                design <- cbind(x, g[eligible, i])
                omitted <- cbind(X[inactive, , drop=FALSE], g[inactive, i])
                reduced <- penalized(design, y, offset, null$coefficients, omitted)
                alternative <- penalized(design, y, offset, c(reduced$beta, 0), omitted)
                method[i] <- "FIRTH"
            }
            lrt <- 2*(alternative$value - reduced$value)
            stopifnot(lrt > 0)
            beta <- tail(alternative$beta, 1)
            se <- if (approximate) abs(beta)/sqrt(lrt) else alternative$se
            values[i, ] <- c(beta, se, lrt, logp(lrt))
        }
    }
    values[flip, "BETA"] <- -values[flip, "BETA"]
    list(index = keep, n = length(y), cases = sum(y), carriers = restricted,
         scores = score[keep], method = method[keep], estimate = values[keep, , drop = FALSE],
         observed = observed[keep], freq = ac[keep]/(2*observed[keep]))
}

expected <- setNames(lapply(traits, predictTrait), traits)
results <- read.delim(file.path(args[2], "results.tsv"), check.names = FALSE, quote = "", comment.char = "")
counts <- read.delim(file.path(args[2], "traits.tsv"), check.names = FALSE, quote = "", comment.char = "")
stopifnot(all(results$TRAIT %in% traits), identical(counts$TRAIT, traits))
for (trait in traits) {
    r <- results[results$TRAIT == trait, ]
    t <- counts[counts$TRAIT == trait, ]
    e <- expected[[trait]]
    v <- bim[e$index, ]
    stopifnot(t$N == e$n, t$CASES == e$cases, t$CONTROLS == e$n - e$cases,
              t$TESTED == nrow(v), t$EXCLUDED == m - nrow(v),
              t$FIRTH_CORRECTED == sum(e$method != "SCORE"), t$FIRTH_FAILED == 0,
              identical(r$ID, v$V2), all(r$CHROM == v$V1), all(r$GENPOS == v$V4),
              all(r$ALLELE0 == (if (first) v$V5 else v$V6)),
              all(r$ALLELE1 == (if (first) v$V6 else v$V5)),
              all(r$N == e$observed), all(abs(r$A1FREQ - e$freq) < 1e-12),
              all(r$TEST == "ADD"), identical(r$CORRECTION, e$method))
    delta <- abs(as.matrix(r[, fields]) - e$estimate)
    scoreError <- max(abs(r$SCORE_LOG10P - e$scores))
    stopifnot(all(is.finite(delta)), is.finite(scoreError), scoreError < 1e-8)
    if (max(delta) > 1e-7) {
        ij <- which(delta == max(delta), arr.ind = TRUE)[1, ]
        stop(scenario, " ", trait, " mismatch at ", r$ID[ij[1]], " ", fields[ij[2]], " error ", max(delta))
    }
    cat(sprintf("%s %s n=%d cases=%d controls=%d tests=%d corrected=%d carriers=%d max_score_logp_error=%.12g max_estimate_error=%.12g\n",
                scenario, trait, e$n, e$cases, e$n - e$cases, nrow(v),
                sum(e$method != "SCORE"), e$carriers, scoreError, max(delta)))
}
