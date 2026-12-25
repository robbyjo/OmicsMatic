# SPDX-License-Identifier: GPL-3.0-or-later
# Independent P230 control, using the original intensities in the extracted table.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4L)
    stop("Run Rscript --vanilla reference.R extracted.tsv design.tsv reference.tsv input-reference.tsv")

read_tsv <- function(path) {
    read.delim(path, colClasses = "character", check.names = FALSE,
               na.strings = NULL, fill = FALSE, comment.char = "")
}
data <- read_tsv(args[1])
design <- read_tsv(args[2])
stopifnot("Protein IDs" %in% names(data), !anyDuplicated(names(data)),
          !anyDuplicated(data[["Protein IDs"]]), nrow(design) > 0L,
          all(c("sample", "group") %in% names(design)),
          !anyDuplicated(design$sample), all(design$sample %in% names(data)),
          all(nzchar(design$group)), all(nzchar(design$sample)))

intensity <- function(x) {
    x[x %in% c("", "NA")] <- NA_character_
    v <- as.numeric(x)
    if (any(!is.na(x) & (!is.finite(v) | v < 0))) stop("Invalid intensity")
    v
}
recorded <- as.matrix(data.frame(lapply(data[design$sample], intensity), check.names = FALSE))
raw <- recorded
raw[raw == 0] <- NA_real_
groups <- unique(design$group)
indices <- lapply(groups, function(g) which(design$group == g))
keep <- rep(TRUE, nrow(raw))
for (cols in indices) {
    observed <- rowSums(!is.na(raw[, cols, drop = FALSE]))
    keep <- keep & (3 * observed >= 2 * length(cols))
}

# Format explicitly to preserve double precision in the TSV.
pair <- function(x) {
    if (!length(x) || anyNA(x)) return(c("NA", "NA"))
    c(sprintf("%.17g", mean(x)), if (length(x) > 1L) sprintf("%.17g", sd(x)) else "NA")
}

# Summarize all groups with recorded zeros intact before applying protein eligibility.
header <- c("protein_id", "group", "eligible", "replicates", "positive", "zero", "absent",
            "recorded_mean", "recorded_sd", "positive_mean", "positive_sd")
lines <- character(nrow(recorded) * length(groups) + 1L)
lines[1] <- paste(header, collapse = "\t")
for (i in seq_len(nrow(recorded))) {
    for (g in seq_along(groups)) {
        cols <- indices[[g]]
        values <- recorded[i, cols]
        present <- values[!is.na(values)]
        positive <- present[present > 0]
        row <- c(data[["Protein IDs"]][i], groups[g], as.integer(keep[i]), length(cols),
                 length(positive), sum(present == 0), sum(is.na(values)),
                 pair(present), pair(positive))
        lines[1L + (i - 1L) * length(groups) + g] <- paste(row, collapse = "\t")
    }
}
writeLines(lines, args[4])

ids <- data[["Protein IDs"]][keep]
raw <- raw[keep, , drop = FALSE]
logged <- log2(raw)
filled <- logged
for (j in seq_len(ncol(logged))) {
    missing <- is.na(logged[, j])
    if (any(missing) && !all(missing))
        filled[missing, j] <- quantile(logged[!missing, j], 0.01, type = 7)
}
header <- c("protein_id", "group", "replicates", "observed", "imputed", "unresolved",
            "raw_mean", "raw_sd", "log2_mean", "log2_sd", "filled_log2_mean", "filled_log2_sd")
lines <- character(length(ids) * length(groups) + 1L)
lines[1] <- paste(header, collapse = "\t")
for (i in seq_along(ids)) {
    for (g in seq_along(groups)) {
        cols <- indices[[g]]
        measured <- cols[!is.na(raw[i, cols])]
        completed <- filled[i, cols]
        unresolved <- sum(is.na(completed))
        imputed <- length(cols) - length(measured) - unresolved
        row <- c(ids[i], groups[g], length(cols), length(measured), imputed, unresolved,
                 pair(raw[i, measured]), pair(logged[i, measured]), pair(completed))
        lines[1L + (i - 1L) * length(groups) + g] <- paste(row, collapse = "\t")
    }
}
writeLines(lines, args[3])
