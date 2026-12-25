# SPDX-License-Identifier: GPL-3.0-or-later
# Reference only. Evaluate every model directly with the historical susieR entry point.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
libs <- strsplit(args[[1]], .Platform$path.sep, fixed = TRUE)[[1]]
stopifnot(all(dir.exists(libs)))
.libPaths(c(libs, .Library), include.site = FALSE)
if (!requireNamespace("susieR", quietly = TRUE) ||
    as.character(packageVersion("susieR")) != "0.12.35") {
    message("SKIP3. Provide the historical susieR 0.12.35 library first.")
    quit(status = 3L)
}
stopifnot(dir.create("reference"))
read_input <- function(file) {
    read.delim(file, check.names = FALSE, colClasses = "character", na.strings = NULL,
               quote = "", comment.char = "", fileEncoding = "UTF-8")
}
write_table <- function(tbl, file) {
    for (key in names(tbl))
        if (is.double(tbl[[key]])) tbl[[key]] <- sprintf("%.17g", tbl[[key]])
    write.table(tbl, file.path("reference", file), sep = "\t", quote = FALSE,
                row.names = FALSE, col.names = TRUE, fileEncoding = "UTF-8")
}
roster <- read_input("roster.tsv")
perms <- read_input("fit/permutations.tsv")
arms <- c("original", "shuffled")
types <- c("eqtl", "pcqtl")
pips <- sets <- stats <- list()
nsets <- matrix(0L, length(arms), nrow(roster), dimnames = list(arms, roster$phenotype_id))
for (k in seq_len(nrow(roster))) {
    r <- roster[k, ]
    design <- read_input(r$design)
    trait <- read_input(r$phenotype)
    stopifnot(identical(design$sample_id, trait$sample_id))
    X <- vapply(design[-1], as.numeric, numeric(nrow(design)))
    y <- as.numeric(trait$value)
    perm <- perms[perms$type == r$type & perms$phenotype_id == r$phenotype_id, "order"]
    stopifnot(length(perm) == 1L)
    take <- as.integer(strsplit(perm, ",", fixed = TRUE)[[1]])
    stopifnot(identical(sort(take), seq_len(nrow(X))))
    for (arm in arms) {
        # The permutation is the sole numerical input taken from Java. Keep the
        # phenotype fixed, preserving all within-row LD under the permutation.
        G <- if (arm == "original") X else X[take, , drop = FALSE]
        fit <- susieR::susie(G, y, L = 10L, coverage = 0.95, min_abs_corr = 0.5)
        stopifnot(isTRUE(fit$converged), length(fit$pip) == ncol(X), all(is.finite(fit$pip)))
        pips[[length(pips) + 1L]] <- data.frame(
            arm = arm, type = r$type, phenotype_id = r$phenotype_id,
            variant_id = colnames(X), pip = unname(fit$pip))
        cs <- fit$sets$cs
        nsets[arm, k] <- length(cs)
        if (length(cs)) {
            stopifnot(length(names(cs)) == length(cs), !anyDuplicated(names(cs)))
            for (id in names(cs)) {
                idx <- cs[[id]]
                stopifnot(length(idx) > 0L, all(idx %in% seq_len(ncol(X))))
                sets[[length(sets) + 1L]] <- data.frame(
                    arm = arm, type = r$type, phenotype_id = r$phenotype_id,
                    cs_id = id, variant_id = colnames(X)[idx], pip = unname(fit$pip[idx]))
            }
        }
    }
}
counts <- matrix(0L, 2L, 2L, dimnames = list(arms, types))
for (arm in arms) {
    for (type in types) {
        observed <- nsets[arm, roster$type == type]
        counts[arm, type] <- sum(observed)
        stats[[length(stats) + 1L]] <- data.frame(
            arm = arm, type = type, phenotypes = length(observed),
            with_signal = sum(observed > 0), num_cs = sum(observed),
            frac_signal = mean(observed > 0))
    }
}
# Compare the sample odds ratio. The conditional estimate from fisher.test differs.
odds <- (counts[1, 1] * counts[2, 2]) / (counts[1, 2] * counts[2, 1])
fisher <- data.frame(original_eqtl = counts[1, 1], original_pcqtl = counts[1, 2],
                     shuffled_eqtl = counts[2, 1], shuffled_pcqtl = counts[2, 2],
                     odds_ratio = odds, p_two_sided = fisher.test(counts)$p.value)
stopifnot(length(sets) > 0L)
write_table(do.call(rbind, pips), "pip.tsv")
write_table(do.call(rbind, sets), "sets.tsv")
write_table(do.call(rbind, stats), "summary.tsv")
write_table(fisher, "fisher.tsv")
