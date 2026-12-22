# SPDX-License-Identifier: GPL-3.0-or-later
# Run with Rscript --vanilla in a new directory. No cohort records required.
suppressPackageStartupMessages(library(logistf))
stopifnot(packageDescription("logistf")$Version == "1.24")
options(digits = 17, warn = 2)
cat(R.version.string, "logistf", packageDescription("logistf")$Version, "\n")
ctrl <- logistf.control(maxit = 300, maxhs = 40, lconv = 1e-9,
                        gconv = 1e-8, xconv = 1e-8, collapse = FALSE)
write_tsv <- function(data, path) {
    if (file.exists(path)) stop(paste("Existing file", path))
    write.table(data, path, sep = "\t", quote = FALSE, row.names = FALSE)
}
run <- function(id, d, family) {
    fixed <- c("G", "A", "B", "C")
    pool <- c("GA", "GB", "GC")
    d <- transform(d, GA = G*A, GB = G*B, GC = G*C)
    file <- function(label) paste0(id, "-", label, ".tsv")
    write_tsv(d, file("input"))
    binary <- family == "firth"
    fit <- function(terms) {
        f <- reformulate(c(fixed, terms), "outcome")
        if (binary) logistf(f, data = d, pl = FALSE, control = ctrl) else lm(f, data = d)
    }
    coefficients <- function(m) {
        v <- if (binary) m$var else vcov(m)
        data.frame(term = names(coef(m)), estimate = unname(coef(m)), std_error = sqrt(diag(v)))
    }
    backward <- NULL
    order <- character()
    while (length(pool)) {
        model <- fit(pool)
        b <- tail(coefficients(model), length(pool))
        if (binary) {
            statistic <- (b$estimate/b$std_error)^2
            prob <- unname(tail(model$prob, length(pool)))
        } else {
            # Refit all reduced models independently of Java's single-QR calculation.
            statistic <- vapply(pool, function(x)
                2 * as.numeric(logLik(model) - logLik(fit(setdiff(pool, x)))), numeric(1))
            prob <- pchisq(statistic, 1, lower.tail = FALSE)
        }
        drop <- which.min(statistic)
        backward <- rbind(backward, data.frame(step = length(order)+1L, b, statistic,
                          p_value = prob, removed = seq_along(pool) == drop))
        order <- c(pool[drop], order)
        pool <- pool[-drop]
    }
    write_tsv(backward, file("backward"))
    path <- NULL
    keep <- character()
    stopped <- FALSE
    for (i in seq_along(order)) {
        term <- order[i]
        lr <- prob <- NA_real_
        action <- "not_tested"
        if (!stopped) {
            trial <- fit(c(keep, term))
            if (binary) {
                test <- logistftest(trial, test = length(coef(trial)), values = 0, control = ctrl)
                stopifnot(names(which(!is.na(test$testcov))) == term, test$df == 1)
                lr <- 2 * diff(test$loglik)
                prob <- test$prob
            } else {
                lr <- 2 * as.numeric(logLik(trial) - logLik(fit(keep)))
                prob <- pchisq(lr, 1, lower.tail = FALSE)
            }
            stopped <- prob >= 0.05
            action <- if (stopped) "stop" else "selected"
            if (!stopped) keep <- c(keep, term)
        }
        path <- rbind(path, data.frame(rank = i, term, likelihood_ratio = lr, p_value = prob,
                                        decision = action))
    }
    write_tsv(path, file("selection"))
    write_tsv(coefficients(fit(keep)), file("coefficients"))
    cat(id, paste(order, collapse = ","), "kept", length(keep), "\n")
}

# Public, grouped case-control counts. The coded ordinal age group plays the role of G
# for a statistical control. It is not a genotype. Interact with alcohol and tobacco
# scores and their product, retaining all lower-order terms.
cells <- datasets::esoph
idx <- rep(seq_len(nrow(cells)), cells$ncases + cells$ncontrols)
es <- data.frame(outcome = unlist(Map(function(a,b) c(rep(1L,a),rep(0L,b)),
                                      cells$ncases, cells$ncontrols)),
                 G = as.numeric(cells$agegp)[idx] - 3, A = as.numeric(cells$alcgp)[idx] - 2,
                 B = as.numeric(cells$tobgp)[idx] - 2)
stopifnot(nrow(es) == 975, sum(es$outcome) == 200)
run("firth_esoph", transform(es, C = A * B), "firth")

set.seed(41606330)
n <- 440
g <- rbinom(n, 2, .32)
a <- rnorm(n)
b <- .52 * a + rnorm(n)
c1 <- rbinom(n, 1, .45)
noise <- rnorm(n)
u <- runif(n)
for (k in 0:3) {
    eta <- -.75 + .19*g + .23*a - .17*b + .3*c1 +
        g * (1.6*a*(k >= 1) - 1.2*b*(k >= 2) + 2.3*c1*(k >= 3))
    d <- data.frame(G = g, A = a, B = b, C = c1)
    run(paste0("firth_", k), transform(d, outcome = as.integer(u < plogis(eta))), "firth")
    run(paste0("linear_", k), transform(d, outcome = eta + noise), "linear")
}
