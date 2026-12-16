# SPDX-License-Identifier: GPL-3.0-or-later
# Direct HyPrColoc comparisons for the seven single-metabolite rows of R034.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, as.character(packageVersion("hyprcoloc")) == "1.0")
suppressPackageStartupMessages(library(hyprcoloc))
options(digits = 17)
out <- normalizePath(args[2], mustWork = TRUE)
sheet <- function(name) {
    as.data.frame(readxl::read_excel(args[1], sheet = name, col_names = FALSE,
        col_types = "text", .name_repair = "unique_quiet"))
}
lead <- sheet("TableS12_ICP_assoc_SNPs")[3:14, ]
reported <- sheet("TableS13_ICP_hyprcoloc")[4:17, ]
write_tsv <- function(t, path) write.table(t, path, sep = "\t", quote = FALSE,
                                         row.names = FALSE, col.names = TRUE, na = "NA")
for (gene in unique(reported[[2]])) {
    locus <- lead[lead[[8]] == gene, ]
    pair <- reported[reported[[2]] == gene, ]
    causal <- pair[pair[[13]] == "Colocalization at causal variant", ]
    regional <- pair[pair[[13]] == "Regional association probability", ]
    stopifnot(nrow(locus) == 1L, nrow(causal) == 1L, nrow(regional) == 1L)
    center <- as.integer(locus[[4]])
    full <- file.path(out, "full", gene)
    focused <- file.path(out, "focused", gene)
    stopifnot(dir.create(focused, recursive = TRUE))
    write_tsv(data.frame(pos = center, effect = locus[[6]], other = locus[[7]],
        beta = locus[[13]], se = locus[[14]], p = locus[[16]], trait = regional[[8]],
        posterior = causal[[9]], candidate = causal[[12]]), file.path(full, "reported.tsv"))
    for (f in c("betas.tsv", "ses.tsv", "markers.tsv")) {
        # Preserve source precision by selecting the original lines.
        lines <- readLines(file.path(full, f))
        pos <- as.integer(sub("^[^:]+:([0-9]+):.*$", "\\1", lines[-1]))
        stopifnot(all(is.finite(pos)))
        writeLines(lines[c(TRUE, abs(pos - center) <= 500000)], file.path(focused, f))
    }
    for (d in c(full, focused)) {
        matrix_file <- function(name) as.matrix(read.delim(file.path(d, name),
            row.names = 1, check.names = FALSE))
        b <- matrix_file("betas.tsv")
        s <- matrix_file("ses.tsv")
        stopifnot(identical(dimnames(b), dimnames(s)), ncol(b) == 2L,
                  identical(colnames(b), c(regional[[8]], "ICP")))
        fit <- hyprcoloc::hyprcoloc(b, s, trait.names = colnames(b), snp.id = rownames(b),
                                     binary.outcomes = c(0L, 1L), snpscores = TRUE)
        stopifnot(nrow(fit$results) == 1L)
        write_tsv(fit$results, file.path(d, "direct.tsv"))
        scores <- data.frame(variant = character(), probability = numeric())
        if (!is.null(fit$snpscores)) {
            v <- fit$snpscores[[1]]
            stopifnot(identical(names(v), rownames(b)))
            scores <- data.frame(variant = names(v), probability = sprintf("%.17g", v))
        }
        write_tsv(scores, file.path(d, "direct-scores.tsv"))
    }
}
