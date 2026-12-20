# SPDX-License-Identifier: GPL-3.0-or-later
# Independent study arithmetic in R. No habitat joins or imputation.
suppressPackageStartupMessages(library(data.table))
setDTthreads(2L)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
numeric_dir <- args[1]
lab <- fread(args[2], sep = "\t", select = c("internal_name", "after_total_bases"),
             colClasses = "character", na.strings = NULL)
lab <- lab[nzchar(internal_name)]
stopifnot(all(endsWith(lab$internal_name, ".fastq.gz")), !anyDuplicated(lab$internal_name))
lab[, id := sub("[.]fastq[.]gz$", "", internal_name)]
lab[, bases := as.numeric(after_total_bases)]
destination <- args[3]
options(digits = 16)
compare <- function(x, y, tolerance = 1e-10) {
    stopifnot(length(x) == length(y), identical(unname(is.na(x)), unname(is.na(y))))
    delta <- max(c(0, abs(x - y)), na.rm = TRUE)
    stopifnot(is.finite(delta), delta <= tolerance)
    delta
}

summary_table <- function(key) {
    d <- fread(file.path(destination, key, "summary.tsv"), sep = "\t")
    setNames(as.numeric(d[[2]]), d[[1]])
}
tab <- fread(file.path(numeric_dir, "merged_singlem_appraise.txt"), sep = "\t")
stopifnot(all(tab$domain %in% c("d__Archaea", "d__Bacteria")), !anyDuplicated(tab[, .(sample, domain)]))
actual <- fread(file.path(destination, "recovery", "recovery.tsv"), sep = "\t")
ref <- tab[, .(a = sum(num_binned), b = sum(num_not_found)), by = sample]
stopifnot(identical(ref$sample, actual$sample), all(ref$a == actual$total_num_binned),
          all(ref$b == actual$total_num_not_found), all(ref$a + ref$b == actual$total))
pct <- 100 * ref$a / (ref$a + ref$b)
a <- summary_table("recovery")
cat("recovery", nrow(ref), sum(is.nan(pct)), compare(pct, actual$prokaryotic_cov),
    compare(c(mean(pct, na.rm=TRUE), median(pct, na.rm=TRUE), sd(pct, na.rm=TRUE)),
            unname(a[c("mean_percent","median_percent","sd_percent")])), "\n")

known <- function(key, filename) {
    d <- fread(file.path(numeric_dir, filename), sep = "\t", quote = "", check.names = FALSE)
    mask <- grepl("s__", d$Lineage, fixed = TRUE)
    ids <- names(d)[-1]
    stopifnot(!anyDuplicated(ids))
    sums <- vapply(ids, function(id) {
        x <- d[[id]]
        root <- sum(x)
        y <- x[mask]
        c(root, sum(y), 100 * (sum(y) / root), sum(round(y / root * 100, digits = 8)))
    }, numeric(4))
    actual <- fread(file.path(destination, key, "fractions.tsv"), sep = "\t", na.strings = "NA", logical01 = FALSE,
                    integer64 = "double", colClasses = list(character = "flat_name"))
    actual[, retained := as.logical(retained)]
    stopifnot(!anyDuplicated(actual$flat_name), setequal(actual$flat_name, union(ids, lab$id)))
    extra <- actual[!flat_name %in% ids]
    stopifnot(all(is.na(extra$root_coverage)), all(is.na(extra$species_annotation)),
              !any(extra$retained), all(extra$after_total_bases == lab$bases[match(extra$flat_name, lab$id)]))
    actual <- actual[match(ids, flat_name)]
    bases <- lab$bases[match(ids, lab$id)]
    use <- !is.na(bases) & bases >= 1e9 & sums[1,] >= 50
    stopifnot(all(use == actual$retained), compare(bases, actual$after_total_bases, 0) == 0)
    a <- summary_table(key)
    stopifnot(sum(use) == a["retained_samples"])
    cat(key, length(ids), nrow(d), sum(mask), sum(use),
        compare(sums[1,], actual$root_coverage), compare(sums[2,], actual$species_coverage),
        compare(sums[3,], actual$species_annotation), compare(sums[4,], actual$speciesfrac, 1.01e-8),
        compare(c(100 * sum(sums[2,use]) / sum(sums[1,use]), mean(sums[3,use])),
                unname(a[c("pooled_percent","average_percent")])), "\n")
}
known("gtdb", "merged.singlem.condensed_otu_gtdbr220.csv")
invisible(gc())
known("expanded", "merged.singlem.condensed_otu_gtdbr220_srMFD.csv")
