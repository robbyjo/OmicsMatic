# SPDX-License-Identifier: GPL-3.0-or-later
# Reference for aggregate covariance matrices. Requires only base R and stats.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 6L)
data <- read.delim(args[1], check.names = FALSE, quote = "", comment.char = "",
                   colClasses = "character", na.strings = NULL)
traits <- data[[1]]
stopifnot(names(data)[1] == "trait", identical(names(data)[-1], traits),
          !anyDuplicated(traits), all(nzchar(traits)))
cv <- as.matrix(data[-1])
storage.mode(cv) <- "double"
rownames(cv) <- traits
k <- as.integer(strsplit(args[2], ",", fixed = TRUE)[[1L]])
rotation <- match.arg(args[3], c("none", "varimax", "promax"))
n <- if (args[4] == "NA") NA_integer_ else as.numeric(args[4])
lower <- as.numeric(args[5])
root <- args[6]
stopifnot(all(is.finite(cv)), dir.create(root, recursive = TRUE))

write_tsv <- function(table, dest) {
    for (name in names(table)) {
        x <- table[[name]]
        if (is.numeric(x)) {
            stopifnot(all(is.finite(x) | is.na(x)))
            table[[name]] <- ifelse(is.na(x), "NA", sprintf("%.17g", x))
        }
    }
    write.table(table, dest, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

r <- cov2cor(cv)
partial <- -cov2cor(solve(r))
diag(partial) <- diag(r) <- 0
squares <- function(x) c(sum(x^2), rowSums(x^2))
raw <- squares(r)
msa <- raw / (raw + squares(partial))
write_tsv(data.frame(trait = c("overall", traits), msa = unname(msa)), file.path(root, "kmo.tsv"))

models <- lapply(k, function(q) {
    model <- factanal(covmat = cv, factors = q, rotation = rotation,
                      n.obs = n, lower = lower, opt = list(factr = 100, maxit = 2000))
    stopifnot(model$converged)
    folder <- file.path(root, paste0("factor-", q))
    stopifnot(dir.create(folder))
    pattern <- unclass(model$loadings)
    labels <- colnames(pattern)
    phi <- if (is.null(model$rotmat)) diag(q) else solve(crossprod(model$rotmat))
    dimnames(phi) <- list(labels, labels)
    ss <- colSums(pattern^2)
    u <- unname(model$uniquenesses)
    write_tsv(data.frame(trait = traits, uniqueness = u, communality = 1 - u, pattern),
              file.path(folder, "loadings.tsv"))
    write_tsv(data.frame(factor = labels, phi), file.path(folder, "phi.tsv"))
    write_tsv(data.frame(factor = labels, ss = ss, proportion = ss / nrow(cv),
                         cumulative = cumsum(ss / nrow(cv))), file.path(folder, "variance.tsv"))
    data.frame(factors = q, df = model$dof, objective = unname(model$criteria["objective"]),
               statistic = if (is.null(model$STATISTIC)) NA_real_ else unname(model$STATISTIC),
               p = if (is.null(model$PVAL)) NA_real_ else unname(model$PVAL))
})
write_tsv(do.call(rbind, models), file.path(root, "models.tsv"))
cat(R.version.string, "\nstats", as.character(packageVersion("stats")), "\n")
