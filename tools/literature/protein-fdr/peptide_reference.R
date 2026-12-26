#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent check on exported tables. No search, calibration or site-level inference.
args <- commandArgs(trailingOnly = TRUE)
check <- function(ok, ...) if (!isTRUE(ok)) stop(..., call. = FALSE)
check(length(args) == 5L && args[4L] %in% c("include", "exclude"),
      "Usage: Rscript --vanilla peptide_reference.R peptides.txt msms.txt JAVA_RESULT_DIR include|exclude FDR")
cutoff <- as.numeric(args[5L])
check(is.finite(cutoff) && cutoff >= 0 && cutoff <= 1, "Expected an FDR in [0,1]")
tol <- 2e-13

# Read only selected columns, preserving blank flags and literal IDs.
read_export <- function(path, wanted, exact = FALSE) {
    header <- readLines(path, n = 1L, encoding = "UTF-8")
    check(length(header) == 1L, "Empty file: ", basename(path))
    fields <- strsplit(sub("^\ufeff", "", header), "\t", fixed = TRUE)[[1L]]
    check(!anyDuplicated(fields) && all(nzchar(fields)) && all(wanted %in% fields),
          "Check column names in ", basename(path))
    if (exact) check(identical(fields, wanted), "Unexpected curve header")
    data <- read.delim(path, header = FALSE, skip = 1L, quote = "", comment.char = "",
                       colClasses = ifelse(fields %in% wanted, "character", "NULL"),
                       col.names = fields, na.strings = character(), check.names = FALSE,
                       blank.lines.skip = FALSE, fill = FALSE, encoding = "UTF-8")
    check(nrow(data) > 0L && all(wanted %in% names(data)), "Check rows of ", basename(path))
    data[wanted]
}

as_pep <- function(x) {
    p <- as.numeric(x)
    check(all(is.finite(p) & p >= 0 & p <= 1), "Invalid PEP")
    p
}

flag <- function(x) {
    check(all(x %in% c("", "+")), "Invalid Reverse or Potential contaminant flag")
    x == "+"
}

integer_text <- function(x) all(grepl("^(0|[1-9][0-9]*)$", x))

p <- read_export(args[1L], c("id", "Sequence", "Reverse", "Potential contaminant",
                             "PEP", "MS/MS IDs", "MS/MS Count", "Best MS/MS"))
s <- read_export(args[2L], c("id", "Sequence", "Reverse", "Peptide ID", "PEP",
                             "Raw file", "Scan number"))
check(integer_text(p$id) && integer_text(s$id) && !anyDuplicated(p$id) && !anyDuplicated(s$id),
      "Invalid or duplicate peptide or PSM ID")
check(!anyDuplicated(p$Sequence) && all(nzchar(p$Sequence)), "Check distinct peptide sequences")
check(integer_text(p[["MS/MS Count"]]) && !any(grepl("^;|;;|;$", p[["MS/MS IDs"]])),
      "Invalid MS/MS links")
links <- strsplit(p[["MS/MS IDs"]], ";", fixed = TRUE)
counts <- lengths(links)
linked <- unlist(links, use.names = FALSE)
check(all(as.numeric(p[["MS/MS Count"]]) == counts) && length(linked) == nrow(s) &&
      !anyDuplicated(linked), "MS/MS counts or link uniqueness failed")
idx <- match(linked, s$id)
check(!anyNA(idx) && all(s[["Peptide ID"]][idx] == rep(p$id, counts)),
      "MS/MS IDs and Peptide ID links are not reciprocal")
best <- p[["Best MS/MS"]]
hit <- match(best, s$id)
check(all((counts == 0L) == (best == "")) &&
      all(s[["Peptide ID"]][hit[counts > 0L]] == p$id[counts > 0L]), "Check Best MS/MS links")
owner <- match(s[["Peptide ID"]], p$id)
check(!anyNA(owner) && all(s$Sequence == p$Sequence[owner]) &&
      all(s$Reverse == p$Reverse[owner]), "Peptide and PSM sequence or Reverse mismatch")
check(all(nzchar(s[["Raw file"]])) && integer_text(s[["Scan number"]]), "Invalid raw scan keys")
contam <- flag(p[["Potential contaminant"]])

columns <- c("level", "pep", "tie_targets", "tie_decoys", "targets", "decoys",
             "mean_pep", "decoy_rate", "plus_one_rate", "decoy_q", "plus_one_q",
             "mean_pass", "decoy_pass", "plus_one_pass")
observed <- read_export(file.path(args[3L], "curves.tsv"), columns, TRUE)
check(all(observed$level %in% c("PEPTIDE", "PSM")), "Unexpected level")

# Sum decimal place values as integer counts to resolve floating-point
# boundary cases. Place one is units, place two is tenths, and so on.
place_sums <- function(text) {
    parts <- strsplit(text, "[Ee]")
    result <- 0
    for (item in parts) {
        m <- sub("^\\+", "", item[1L])
        d <- utf8ToInt(sub(".", "", m, fixed = TRUE)) - 48L
        if (!any(d)) next
        e <- if (length(item) == 2L) as.integer(item[2L]) else 0L
        dot <- regexpr(".", m, fixed = TRUE)[1L]
        whole <- if (dot < 0L) nchar(m) else dot - 1L
        pos <- seq_along(d) - whole - e + 1L
        check(all(d >= 0L & d <= 9L) && !any(pos < 1 & d > 0) && max(pos) <= 10000,
              "Invalid decimal probability")
        if (max(pos) > length(result)) result <- c(result, numeric(max(pos) - length(result)))
        take <- pos > 0L
        result[pos[take]] <- result[pos[take]] + d[take]
    }
    result
}
threshold <- place_sums(args[5L])
at_most <- function(lhs, n) {
    size <- max(length(lhs), length(threshold))
    delta <- c(lhs, numeric(size - length(lhs))) -
        n * c(threshold, numeric(size - length(threshold)))
    carry <- 0
    for (d in rev(delta[-1L])) carry <- ceiling((d + carry) / 10)
    delta[1L] + carry <= 0
}

# Each block ends after its last equal PEP. Retain separate rows when
# multiple reports refer to one scan. Never impute undefined estimates.
compare_level <- function(level, data, contaminant) {
    retain <- args[4L] == "include" | !contaminant
    pep <- as_pep(data$PEP)[retain]
    decoy <- flag(data$Reverse)[retain]
    check(length(pep) > 0L, "Empty population for ", level)
    order_pep <- order(pep, method = "radix")
    pep <- pep[order_pep]
    decoy <- decoy[order_pep]
    end <- which(!duplicated(pep, fromLast = TRUE))
    targets <- cumsum(!decoy)[end]
    decoys <- cumsum(decoy)[end]
    defined <- targets > 0
    denom <- ifelse(defined, targets, NA_real_)
    mean_pep <- cumsum(pep * (!decoy))[end] / denom
    if (!any(decoy)) denom[] <- NA_real_
    decoy_rate <- decoys / denom
    plus_one_rate <- (decoys + 1) / denom
    minimum_q <- function(x) rev(cummin(rev(pmin(1, x))))
    decoy_q <- minimum_q(decoy_rate)
    plus_one_q <- minimum_q(plus_one_rate)

    mean_pass <- as.integer(mean_pep <= cutoff)
    near <- which(abs(mean_pep - cutoff) <= tol)
    if (length(near)) {
        raw <- data$PEP[retain][order_pep][!decoy]
        # A nondecreasing mean only crosses the cutoff once. Binary search
        # the near-cutoff prefixes, including ties in their entirety.
        lo <- 0L
        hi <- length(near) + 1L
        while (lo + 1L < hi) {
            mid <- (lo + hi) %/% 2L
            n <- targets[near[mid]]
            if (at_most(place_sums(raw[seq_len(n)]), n)) lo <- mid else hi <- mid
        }
        mean_pass[near] <- as.integer(seq_along(near) <= lo)
    }
    q_pass <- function(rate, numerator) {
        pass <- as.integer(pmin(rate, 1) <= cutoff)
        if (cutoff < 1) {
            for (i in which(abs(rate - cutoff) <= tol))
                pass[i] <- as.integer(at_most(numerator[i], targets[i]))
        }
        rev(cummax(rev(pass)))
    }
    expected <- data.frame(pep = pep[end], tie_targets = diff(c(0, targets)),
                           tie_decoys = diff(c(0, decoys)), targets, decoys, mean_pep,
                           decoy_rate, plus_one_rate, decoy_q, plus_one_q, mean_pass,
                           decoy_pass = q_pass(decoy_rate, decoys),
                           plus_one_pass = q_pass(plus_one_rate, decoys + 1))
    obs <- observed[observed$level == level, , drop = FALSE]
    check(nrow(obs) == length(end), level, " threshold count mismatch")
    max_error <- 0
    for (name in names(expected)) {
        ref <- expected[[name]]
        text <- obs[[name]]
        ok <- is.na(ref) == (text == "")
        use <- !is.na(ref)
        if (name %in% c("tie_targets", "tie_decoys", "targets", "decoys") ||
            endsWith(name, "_pass")) {
            ok[use] <- ok[use] & text[use] == as.character(as.integer(ref[use]))
        } else {
            value <- as.numeric(text[use])
            error <- abs(value - ref[use])
            scale <- if (name == "pep") abs(ref[use]) else pmax(1, abs(ref[use]))
            ok[use] <- ok[use] & is.finite(value) & error <= tol * scale
            max_error <- max(max_error, error)
        }
        check(all(ok), level, " mismatch in ", name, " at block ", which(!ok)[1L])
    }
    scan_count <- multiple <- extra <- NA_integer_
    if (level == "PSM") {
        scan <- paste(data[["Raw file"]][retain], data[["Scan number"]][retain], sep = "\t")
        multiplicity <- tabulate(match(scan, unique(scan)))
        scan_count <- length(multiplicity)
        multiple <- sum(multiplicity > 1L)
        extra <- length(scan) - scan_count
    }
    data.frame(level, rows = length(pep), blocks = length(end), targets = sum(!decoy),
               decoys = sum(decoy), zero_pep = sum(pep == 0), contaminants = sum(contaminant[retain]),
               scans = scan_count, repeated_scans = multiple, excess_matches = extra,
               unlinked_peptides = if (level == "PEPTIDE") sum(counts[retain] == 0L) else NA_integer_,
               near_cutoff = sum(abs(c(mean_pep, decoy_q, plus_one_q) - cutoff) <= tol, na.rm = TRUE),
               max_abs_error = max_error)
}

results <- rbind(compare_level("PEPTIDE", p, contam), compare_level("PSM", s, contam[owner]))
write.table(results, file = stdout(), sep = "\t", quote = FALSE, row.names = FALSE, na = "")
