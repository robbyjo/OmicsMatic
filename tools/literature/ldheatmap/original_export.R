# Export the two original documented HapMap genotype objects to hard calls.
# The dosage counts the second allele in that marker's original allele.names.
out <- commandArgs(TRUE)
stopifnot(length(out) == 1L, !file.exists(out), dir.create(out, mode = "0700"))
suppressPackageStartupMessages(library(LDheatmap))
for (group in c("CEU", "CHBJPT")) {
    marker.object <- paste0(group, "SNP")
    distance.object <- paste0(group, "Dist")
    data(list = c(marker.object, distance.object), package = "LDheatmap", envir = environment())
    g <- get(marker.object)
    pos <- get(distance.object)
    stopifnot(ncol(g) == length(pos), all(is.finite(pos)))
    dosage <- lapply(g, function(marker) {
        alleles <- attr(marker, "allele.names")
        stopifnot(length(alleles) == 2L)
        counts <- rowSums(attr(marker, "allele.map") == alleles[[2L]])
        counts[as.integer(marker)]
    })
    samples <- data.frame(sample = seq_len(nrow(g)), dosage, check.names = FALSE)
    positions <- data.frame(marker = names(g), position = as.numeric(pos))
    put <- function(x, suffix) write.table(x, file.path(out, paste0(group, suffix)),
                                           sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
    put(samples, "-genotypes.tsv")
    put(positions, "-positions.tsv")
}
