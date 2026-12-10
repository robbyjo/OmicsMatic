# Original expression-bin results for the package's two precomputed ENCODE experiments.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, dir.exists(args[1]), !file.exists(args[2]))
.libPaths(c(normalizePath(args[1]), .libPaths()))
suppressPackageStartupMessages(library(dupRadar))
stopifnot(as.character(packageVersion("dupRadar")) %in% c("1.36.0", "1.44.0"))
data(dupRadar_examples, package = "dupRadar")
stopifnot(identical(names(dupRadar_examples), c("dm", "dm.bad")))
dir.create(args[2])

write_tsv <- function(frame, path) {
    for (col in names(frame)) {
        if (is.numeric(frame[[col]])) frame[[col]] <- sprintf("%.17g", frame[[col]])
    }
    write.table(frame, file = path, sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
for (sample in names(dupRadar_examples)) {
    dm <- dupRadar_examples[[sample]]
    rownames(dm) <- seq_len(nrow(dm))
    dest <- file.path(args[2], sample)
    dir.create(dest)
    write_tsv(dm, file.path(dest, "rates.tsv"))
    bins <- list()
    members <- list()
    for (i in seq_len(20)) {
        upper <- i / 20
        lower <- upper - 0.05
        low_rpk <- unname(quantile(dm$RPK, lower))
        high_rpk <- unname(quantile(dm$RPK, upper))
        subset <- dupRadar::getDupMatBin(upper, 0.05, "RPK", dm)
        fraction <- dupRadar::getBinDuplication(upper, 0.05, dm)
        stopifnot(identical(unname(fraction), unname(subset$dupRate)))
        below <- dm$RPK < high_rpk
        bins[[i]] <- data.frame(lower_p = lower, upper_p = upper, lower_RPK = low_rpk,
            upper_RPK = high_rpk, genes = nrow(subset), mean_RPK_1dp = dupRadar::getBinRpkMean(upper, 0.05, dm),
            cumulative_dups = sum(dm$dupsPerId[below]), cumulative_all = sum(dm$allCounts[below]),
            cumulative_dup_fraction = dupRadar::getRpkCumulativeReadCountFraction(upper, dm))
        members[[i]] <- data.frame(upper_p = rep(upper, nrow(subset)), input_row = as.integer(rownames(subset)),
            ID = subset$ID, RPK = subset$RPK, dupRate = fraction)
    }
    write_tsv(do.call(rbind, bins), file.path(dest, "bins.tsv"))
    write_tsv(do.call(rbind, members), file.path(dest, "members.tsv"))
}
