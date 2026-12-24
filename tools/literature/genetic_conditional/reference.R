# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base-R reference for the saturated two-predictor calculations.
# The caller checks the published risk.RData SHA-256 before running this file.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
fixtures <- args[2]
out <- args[3]
if (!dir.exists(out)) stopifnot(dir.create(out))
stopifnot(length(list.files(out, all.files = TRUE, no.. = TRUE)) == 0)

# R's lower triangle in column order is the packed upper triangle by row.
pairs <- function(ids) {
    z <- outer(ids, ids, function(x, y) paste(y, x, sep = ":"))
    z[lower.tri(z, diag = TRUE)]
}
read_matrix <- function(folder, stem) {
    m <- as.matrix(read.delim(file.path(fixtures, folder, paste0(stem, ".tsv")),
                              check.names = FALSE, row.names = "id"))
    stopifnot(identical(rownames(m), colnames(m)))
    m
}
write_tsv <- function(x, name) {
    for (i in seq_along(x)) {
        if (is.double(x[[i]])) x[[i]] <- sprintf("%.17g", x[[i]])
    }
    write.table(x, file.path(out, name), row.names = FALSE, quote = FALSE, sep = "\t")
}
write_matrix <- function(m, ids, name) {
    dimnames(m) <- list(NULL, ids)
    write_tsv(data.frame(id = ids, m, check.names = FALSE), name)
    name
}

# For arbitrary linear combinations u and v, cov(u, v) = u' S v.
# Ordinary transposition, never complex conjugation, keeps this analytic.
statistics <- function(s, fixed_sd) {
    unit <- diag(nrow(s))
    covar <- function(u, v) drop(t(u) %*% s %*% v)
    sdv <- function(u) sqrt(covar(u, u))
    corr <- function(u, v) covar(u, v) / (sdv(u) * sdv(v))
    projection <- function(u, v) v * (covar(u, v) / covar(v, v))
    predictors <- c("A", "B")
    e <- function(label) unit[, match(label, colnames(s))]
    a <- e("A")
    b <- e("B")
    values <- c()
    append_stats <- function(i, j, target, stats) {
        names(stats) <- paste(names(stats), i, j, target, sep = "\t")
        values <<- c(values, stats)
    }
    append_stats("A", "B", "NA", c(
        predictor_rg = corr(a, b),
        variance_difference = covar(a, a) - covar(b, b)))
    for (i in predictors) {
        j <- setdiff(predictors, i)
        u <- e(i)
        v <- e(j)
        shared <- projection(u, v)
        residual <- u - shared
        append_stats(i, j, "NA", c(
            adjustment_loading = sdv(v),
            shared_loading = covar(u, v / sdv(v)),
            residual_loading = sdv(residual),
            standardized_residual_loading = sdv(residual) / sdv(u),
            residual_variance = covar(residual, residual),
            residual_fraction = covar(residual, residual) / covar(u, u)))
    }
    for (target in setdiff(colnames(s), predictors)) {
        y <- e(target)
        slopes <- solve(s[predictors, predictors], s[predictors, target])
        beta <- function(i) slopes[[i]] * sdv(e(i)) / sdv(y)
        error <- y - slopes[["A"]] * a - slopes[["B"]] * b
        for (i in predictors) {
            j <- setdiff(predictors, i)
            u <- e(i)
            v <- e(j)
            shared <- projection(u, v)
            residual <- u - shared
            append_stats(i, j, target, c(
                rg = corr(u, y),
                slope = slopes[[i]],
                beta = beta(i),
                beta_fixed_scale = slopes[[i]] * fixed_sd[[i]] / fixed_sd[[target]],
                residual_rg = corr(residual, y),
                partial_rg = corr(residual, y - projection(y, v)),
                shared_covariance = covar(shared, y),
                residual_covariance = covar(residual, y),
                shared_fraction = covar(shared, y) / covar(u, y),
                unique_fraction = covar(residual, y) / covar(u, y)))
        }
        append_stats("A", "B", target, c(
            rg_difference = corr(a, y) - corr(b, y),
            beta_difference = beta("A") - beta("B"),
            outcome_residual_variance = covar(error, error)))
    }
    values
}

reference <- function(panel, s, v) {
    fixed <- sqrt(diag(s))
    estimate <- statistics(s, fixed)
    ij <- which(lower.tri(s, diag = TRUE), arr.ind = TRUE)
    # Perturb both copies of an off-diagonal entry in one step. Each
    # derivative belongs to a distinct observed moment, including variances.
    h <- 1e-20
    jacobian <- vapply(seq_len(nrow(ij)), function(k) {
        i <- ij[k, 1]
        j <- ij[k, 2]
        z <- s + 0i
        z[i, j] <- z[j, i] <- s[i, j] + h * 1i
        Im(statistics(z, fixed)) / h
    }, numeric(length(estimate)))
    se <- sqrt(diag(jacobian %*% v %*% t(jacobian)))
    stopifnot(all(is.finite(estimate)), all(is.finite(se)), all(se > 0),
              !anyDuplicated(names(estimate)), length(estimate) == 14 + 23 * (nrow(s) - 2))
    keys <- do.call(rbind, strsplit(names(estimate), "\t", fixed = TRUE))
    z <- estimate / se
    margin <- qnorm(0.975) * se
    data.frame(panel, statistic = keys[, 1], trait = keys[, 2], other = keys[, 3],
               target = keys[, 4], estimate, se, z, p = 2 * pnorm(-abs(z)),
               lower = estimate - margin, upper = estimate + margin, row.names = NULL)
}

inputs <- list()
for (panel in c("basic4", "cholesky2", "hierarchical6", "nonperfect4", "regression3")) {
    s <- read_matrix(panel, "S")
    v <- read_matrix(panel, "V")
    stopifnot(identical(colnames(v), pairs(colnames(s))))
    inputs[[panel]] <- list(s = s, v = v)
}
example <- new.env(parent = emptyenv())
load(file.path(args[1], "risk.RData"), envir = example)
risk <- example$LDSCoutput_risk_taking
stopifnot(identical(colnames(risk$S), c("speeding", "drinking", "smoking", "sexual_partners")))
inputs$risk <- list(s = risk$S, v = risk$V)
inputs$risk_permuted <- list(s = risk$S, v = risk$V, order = c(4L, 2L, 1L, 3L))

manifest <- list()
results <- list()
for (panel in names(inputs)) {
    input <- inputs[[panel]]
    ids <- LETTERS[seq_len(nrow(input$s))]
    dimnames(input$s) <- list(ids, ids)
    stopifnot(isSymmetric(input$s), isSymmetric(input$v), nrow(input$v) == length(pairs(ids)))
    ord <- if (is.null(input$order)) seq_along(ids) else input$order
    # Map the permuted triangular order back to the original sampling indices.
    packed <- matrix(0L, length(ids), length(ids))
    packed[lower.tri(packed, diag = TRUE)] <- seq_len(nrow(input$v))
    packed[upper.tri(packed)] <- t(packed)[upper.tri(packed)]
    packed <- packed[ord, ord]
    index <- packed[lower.tri(packed, diag = TRUE)]
    s <- input$s[ord, ord]
    v <- input$v[index, index]
    results[[panel]] <- reference(panel, s, v)
    manifest[[panel]] <- data.frame(
        panel,
        covariance = write_matrix(s, ids[ord], paste0(panel, "-S.tsv")),
        sampling = write_matrix(v, pairs(ids[ord]), paste0(panel, "-V.tsv")))
}
ordered <- function(x) x[order(x$statistic, x$trait, x$other, x$target), -1]
stopifnot(isTRUE(all.equal(ordered(results$risk), ordered(results$risk_permuted),
                           check.attributes = FALSE, tolerance = 1e-12)))
write_tsv(do.call(rbind, results), "reference.tsv")
write_tsv(do.call(rbind, manifest), "panels.tsv")
