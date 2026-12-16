# Independent R calculations on each genuine reported chart, before study feature selection.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2L) stop("Usage: Rscript david_p103_reference.R PREPARED NEW_OUTPUT")
prepared <- args[[1L]]
output <- args[[2L]]
if (!dir.create(output, recursive = TRUE)) stop("Output directory already exists")
groups <- c("ddg2p", "dnw", "denovo_novel", "no-trios_novel")
for (group in groups) {
    tab <- read.delim(file.path(prepared, paste0(group, "-chart.txt")), check.names = FALSE,
                      stringsAsFactors = FALSE, quote = "", comment.char = "")
    hits <- tab[["Count"]]
    population.hits <- tab[["Pop Hits"]]
    total <- tab[["Pop Total"]]
    draws <- tab[["List Total"]]
    tab$reference_ease <- phyper(hits - 2L, population.hits, total - population.hits,
                                 draws - 1L, lower.tail = FALSE)
    tab$reference_mass <- dhyper(hits - 1L, population.hits, total - population.hits, draws - 1L)
    tab$reference_fisher <- phyper(hits - 1L, population.hits, total - population.hits,
                                   draws, lower.tail = FALSE)
    tab$reference_fold <- (hits / draws) / (population.hits / total)
    for (category in unique(tab$Category)) {
        positions <- which(tab$Category == category)
        p <- tab$PValue[positions]
        bon <- tab$Bonferroni[positions]
        informative <- (p > 0 & p < 0.01 & bon > 0 & bon < 0.9)
        estimates <- log1p(-bon[informative]) / log1p(-p[informative])
        if (!length(estimates)) stop("No informative historical correction values")
        tests <- as.integer(round(median(estimates)))
        if (length(positions) > tests) stop("Impossible testing-family estimate")
        tab$inferred_tests[positions] <- tests
        tab$reconstructed_sidak[positions] <- -expm1(tests * log1p(-p))
        tab$bh_from_reported_p_with_inferred_tests[positions] <- p.adjust(p, method = "BH", n = tests)
        tab$bh_from_exact_p_with_inferred_tests[positions] <- p.adjust(tab$reference_ease[positions],
                                                                        method = "BH", n = tests)
        tab$bh_from_reported_subset[positions] <- p.adjust(p, method = "BH")
    }
    keep <- c("Category", "Term", "Count", "PValue", "Fold Enrichment", "Bonferroni", "Benjamini",
              "reference_ease", "reference_mass", "reference_fisher", "reference_fold", "inferred_tests",
              "reconstructed_sidak", "bh_from_reported_p_with_inferred_tests",
              "bh_from_exact_p_with_inferred_tests", "bh_from_reported_subset")
    options(digits = 17)
    write.table(tab[keep], file.path(output, paste0(group, "-statistics.tsv")), sep = "\t",
                quote = FALSE, row.names = FALSE)
}
