# SPDX-License-Identifier: GPL-3.0-or-later
# Independent row orientation, scaling and signed Pearson correlation.
args <- commandArgs(TRUE)
if (length(args) != 2L || file.exists(args[2])) stop("Usage: Rscript --vanilla reference.R betas.tsv NEW")
raw <- read.delim(args[1], check.names = FALSE, colClasses = "character",
                  quote = "", comment.char = "", na.strings = character())
ids <- raw[[1]]
stopifnot(names(raw)[1] == "SNP", length(ids) >= 2L, !anyDuplicated(ids), "ApoB" %in% names(raw))
x <- as.matrix(raw[, -1, drop = FALSE])
storage.mode(x) <- "double"
stopifnot(all(is.finite(x)), all(x[, "ApoB"] != 0))
scaled <- x * sign(x[, "ApoB"]) / apply(abs(x), 1L, max)
constant <- apply(scaled, 1L, function(v) all(v == v[1L]))
# A constant profile necessarily has undefined Pearson correlations.
rho <- suppressWarnings(stats::cor(t(scaled)))
pairs <- t(combn(seq_along(ids), 2L))
r <- rho[pairs]
stopifnot(identical(unname(is.na(r)), unname(constant[pairs[, 1L]] | constant[pairs[, 2L]])))
decimal <- function(v) sprintf("%.17g", v)
if (!dir.create(args[2])) stop("Cannot create the R output directory")
save_tsv <- function(data, file) {
    write.table(data, file.path(args[2], file), sep = "\t", quote = FALSE, row.names = FALSE,
                fileEncoding = "UTF-8")
}
formatted <- matrix(decimal(scaled), nrow = nrow(scaled), dimnames = dimnames(scaled))
save_tsv(data.frame(SNP = ids, formatted, check.names = FALSE), "scaled.tsv")
save_tsv(data.frame(SNP1 = ids[pairs[, 1L]], SNP2 = ids[pairs[, 2L]], pearson = decimal(r)), "profiles.tsv")
