#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Independent base R comparison for quantitative S-LDSC controls in P092.
# EthanZhaoChem/Crohns-Disease-scATAC-seq-Analysis, ec3570ab3f112b29905a7f744d640f1f3434c173
# 11ldsc/4.1post_process.R and 4.2summary.R. The figure-based test is separate.
# Rscript --vanilla taustar.R MODELS.tsv OUTPUT.tsv

require_valid <- function(ok, ...) {
    if (!isTRUE(ok)) stop(..., call. = FALSE)
}

input <- function(path) {
    if (!file.exists(path)) {
        message("SKIP3. Restore missing comparison file ", path)
        quit(status = 3L)
    }
    path
}

table_of <- function(path, header = TRUE, sep = "") {
    d <- read.table(input(path), header = header, sep = sep, quote = "", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character",
                    row.names = NULL, na.strings = character(), fill = FALSE)
    require_valid(nrow(d) > 0L && !anyDuplicated(names(d)) && !anyNA(d), "Check table ", path)
    d
}

numbers <- function(x, where) {
    values <- suppressWarnings(as.numeric(x))
    require_valid(length(values) > 0L && all(is.finite(values)), "Expected finite numbers in ", where)
    values
}

chromosome <- function(model, chr) {
    stem <- function(pattern) sub("@", as.character(chr), pattern, fixed = TRUE)
    annot <- paste0(stem(model$annot_chr), ".annot.gz")
    count <- paste0(stem(model$m_chr), ".l2.M_5_50")
    m <- numbers(scan(input(count), what = character(), quiet = TRUE), count)
    require_valid(length(m) == 1L && m > 0 && m == floor(m), "Expected one reference count in ", count)

    d <- table_of(annot)
    require_valid(ncol(d) == 5L && nrow(d) >= 2L && all(d[[1L]] == as.character(chr)),
                  "Expected one five-column annotation for chromosome ", chr, " in ", annot)
    a <- numbers(d[[5L]], annot)
    # Sum within-chromosome squares over all rows, with no common-variant filter.
    c(rows = length(a), ss = (length(a) - 1) * var(a), reference = m)
}

estimate <- function(model) {
    prefix <- model$path
    results <- table_of(paste0(prefix, ".results"))
    expected <- c("Category", "Enrichment", "Enrichment_std_error", "Enrichment_p")
    require_valid(all(expected %in% names(results)) && results$Category[1L] == model$column &&
                  !anyDuplicated(results$Category), "Check the first target in ", prefix, ".results")
    enrich <- numbers(unlist(results[1L, expected[-1L]], use.names = FALSE), prefix)
    require_valid(enrich[2L] >= 0 && enrich[3L] >= 0 && enrich[3L] <= 1,
                  "Invalid enrichment error or probability in ", prefix)

    log <- readLines(input(paste0(prefix, ".log")), warn = FALSE)
    line <- grep("^\\s*Total\\s+Observed\\s+scale\\s+h2:", log, value = TRUE)
    require_valid(length(line) == 1L, "Expected one observed-scale h2 in ", prefix, ".log")
    pair <- strsplit(trimws(sub("^.*h2:", "", line)), "\\s*\\(\\s*")[[1L]]
    require_valid(length(pair) == 2L && endsWith(pair[2L], ")"), "Check h2 (se) in ", prefix, ".log")
    h2 <- numbers(pair[1L], prefix)
    require_valid(h2 > 0 && numbers(sub("\\)$", "", pair[2L]), prefix) >= 0, "Invalid h2 or SE in ", prefix)

    deletes <- table_of(paste0(prefix, ".part_delete"), header = FALSE)
    require_valid(nrow(deletes) == 200L && ncol(deletes) == nrow(results),
                  "Expected 200 delete replicates with one column per category in ", prefix)
    coefficients <- numbers(deletes[[1L]], prefix)
    totals <- rowSums(vapply(1:22, function(chr) chromosome(model, chr),
                            c(rows = 0, ss = 0, reference = 0)))
    rows <- unname(totals["rows"])
    reference <- unname(totals["reference"])
    s <- sqrt(unname(totals["ss"]) / (rows - 22))
    require_valid(is.finite(s) && s > 0 && is.finite(reference), "Check annotation variance in ", prefix)

    # The released postprocessing fixes M, SD and the logged h2 across all deletes.
    scaled <- coefficients * (s * reference / h2)
    location <- mean(scaled)
    error <- sqrt((199^2 / 200) * var(scaled))
    require_valid(is.finite(error) && error > 0 && is.finite(location / error),
                  "Unresolved standardized effect or SE in ", prefix)
    z <- location / error
    data.frame(family = model$family, trait = model$trait, annotation = model$annotation,
               sd = s, reference = reference, rows = rows, h2 = h2, mean = location, se = error,
               z = z, p_two = 2 * pnorm(-abs(z)), p_positive = pnorm(-z),
               q_script = NA_real_, q_figure = NA_real_, hit_script = FALSE, hit_figure = FALSE,
               enrichment = enrich[1L], enrichment_se = enrich[2L], enrichment_p = enrich[3L])
}

run <- function(args) {
    require_valid(length(args) == 2L, "Usage: Rscript --vanilla taustar.R MODELS.tsv OUTPUT.tsv")
    require_valid(!file.exists(args[2L]), "Choose a fresh output file.")
    models <- table_of(args[1L], sep = "\t")
    fields <- c("family", "family_size", "trait", "annotation", "format", "path", "column",
                "annot_chr", "m_chr")
    require_valid(identical(names(models), fields) && all(models$format == "ldsc") &&
                  all(nzchar(trimws(unlist(models)))) && !anyDuplicated(models[c("family", "trait", "annotation")]),
                  "Check the manifest columns, ldsc format and unique family/trait/annotation keys.")
    paths <- unlist(models[c("path", "annot_chr", "m_chr")], use.names = FALSE)
    require_valid(all(grepl("^(?:/|[A-Za-z]:[/\\\\]|\\\\\\\\)", paths, perl = TRUE)) &&
                  all(grepl("^[^@]*@[^@]*$", c(models$annot_chr, models$m_chr))),
                  "Use absolute prefixes and exactly one @ in each chromosome pattern.")
    families <- split(seq_len(nrow(models)), models$family)
    for (group in families) {
        f <- models[group, , drop = FALSE]
        require_valid(all(numbers(f$family_size, f$family[1L]) == nrow(f)) &&
                      length(unique(f$trait)) * length(unique(f$annotation)) == nrow(f),
                      "Incomplete trait-by-annotation family ", f$family[1L])
    }

    out <- do.call(rbind, lapply(seq_len(nrow(models)), function(i) estimate(models[i, , drop = FALSE])))
    for (group in families) {
        # Source scripts pool the positive pairs across all traits in a family.
        positive <- group[out$mean[group] > 0]
        if (length(positive)) out$q_script[positive] <- p.adjust(out$p_two[positive], method = "BH")
        # Figure 6 interpretation keeps both signs and adjusts each trait separately.
        for (idx in split(group, out$trait[group])) {
            out$q_figure[idx] <- p.adjust(out$p_positive[idx], method = "BH")
        }
    }
    out$hit_script <- !is.na(out$q_script) & out$q_script < 0.1
    out$hit_figure <- out$q_figure < 0.1
    for (field in names(out)[vapply(out, is.numeric, logical(1))]) {
        out[[field]] <- sprintf("%.17g", out[[field]])
    }
    write.table(out, file = args[2L], sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}

tryCatch(run(commandArgs(trailingOnly = TRUE)), error = function(e) {
    message("FAIL2. ", conditionMessage(e), " Check the original inputs and retry with a new output.")
    quit(status = 2L)
})
