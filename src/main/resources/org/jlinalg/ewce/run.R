# SPDX-License-Identifier: GPL-3.0-or-later
# Original EWCE bootstrap analysis. RDS stores the authors' complete return object.
a <- commandArgs(trailingOnly = TRUE)
if (length(a) != 20L) stop("EWCE wrapper received incomplete options")
flag <- function(i) identical(a[[i]], "true")
finish_error <- function(message, code) {
    writeLines(message, "source-error.txt")
    message(message)
    quit(save = "no", status = code)
}
if (!requireNamespace("EWCE", quietly = TRUE)) {
    finish_error("Install EWCE 1.16.0 and its dependencies or select a matching --r-library", 3L)
}
if (as.character(utils::packageVersion("EWCE")) != "1.16.0") {
    finish_error(paste("Expected EWCE 1.16.0. Installed version is", utils::packageVersion("EWCE")), 3L)
}
read_genes <- function(path) {
    values <- trimws(readLines(path, warn = FALSE))
    values <- values[nzchar(values)]
    if (!length(values) || any(grepl("[[:space:]]", values))) {
        stop("Supply one gene symbol per nonempty line with no header in ", path)
    }
    values
}
level <- as.integer(a[[4]])
reps <- as.integer(a[[5]])
notes <- character()
note <- function(text) notes <<- unique(c(notes, text))
effective_hits <- NA_integer_

run <- function() {
    ctd <- readRDS(a[[1]])
    hits <- read_genes(a[[2]])
    background <- if (nzchar(a[[3]])) read_genes(a[[3]]) else NULL
    if (length(unique(hits)) != length(hits)) {
        note("Duplicate input gene symbols were supplied. Original EWCE evaluates distinct eligible hit genes.")
    }
    desc <- utils::packageDescription("EWCE")
    writeLines(c(paste("EWCE", desc$Version), paste("package-library", find.package("EWCE")),
                 paste("orthogene", utils::packageVersion("orthogene")),
                 paste("input-hit-lines", length(hits)), paste("unique-input-hits",length(unique(hits))),
                 paste("input-background", if (is.null(background)) "automatic" else length(unique(background))),
                 paste("min_genes_environment", Sys.getenv("min_genes", unset = "unset (original default 4)")),
                 paste("RNG", paste(RNGkind(), collapse=" / ")), R.version.string), "runtime-versions.txt")
    if (nzchar(a[[6]])) set.seed(as.integer(a[[6]]))
    result <- EWCE::bootstrap_enrichment_test(
        sct_data = ctd, hits = hits, bg = background, genelistSpecies = a[[8]], sctSpecies = a[[9]],
        sctSpecies_origin = a[[10]], output_species = a[[11]], method = a[[12]],
        reps = reps, no_cores = as.integer(a[[7]]), annotLevel = level, geneSizeControl = flag(13),
        controlledCT = if (nzchar(a[[14]])) a[[14]] else NULL,
        mtc_method = if (a[[15]] == "null") NULL else a[[15]], sort_results = flag(16),
        standardise_sct_data = flag(17), standardise_hits = flag(18), store_gene_data = flag(19),
        localHub = flag(20), verbose = TRUE)
    if (is.null(result$results) || !nrow(result$results) || !is.matrix(result$bootstrap_data) ||
        nrow(result$bootstrap_data) != reps || ncol(result$bootstrap_data) != nrow(result$results) ||
        length(result$hit.cells) != nrow(result$results)) {
        stop("Original bootstrap object has inconsistent hit, cell-type or replicate dimensions")
    }
    dir.create("original", showWarnings = FALSE)
    saveRDS(result, "original/ewce.rds")
    if (!is.na(effective_hits)) {
        cat("effective-hit-count", effective_hits, "\n", file = "runtime-versions.txt", append = TRUE)
        if (!effective_hits) stop("No eligible hit genes remain after original gene mapping and filtering")
        if (effective_hits != length(unique(hits))) note(paste("Original mapping and filtering retained", effective_hits,
            "hit genes from", length(unique(hits)), "distinct submitted symbols. Inspect the CTD, background and species."))
    }
    options(digits = 17)
    utils::write.table(result$results, "results.tsv", row.names = FALSE, quote = FALSE, sep = "\t", na = "NA")
}
tryCatch(withCallingHandlers(run(),
    message = function(m) {
        line <- conditionMessage(m)
        pattern <- "([0-9][0-9,]*) hit gene\\(s\\) remain after filtering"
        cap <- regmatches(line, regexec(pattern, line, perl = TRUE))[[1]]
        if (length(cap) == 2L) effective_hits <<- as.integer(gsub(",", "", cap[[2]]))
    },
    warning = function(w) note(paste("Original R warning.", conditionMessage(w), "Inspect runtime.log."))),
    error = function(e) {
        reason <- conditionMessage(e)
        unavailable <- grepl("cannot open URL|failed to download|unable to download|could not resolve host|failed to connect|failed to load resource|no internet connection|unable to retrieve|unable to access index for repository|not found in local cache", reason, ignore.case = TRUE)
        if (unavailable) finish_error(paste(reason, "Restore the named annotation resource, or configure the appropriate Hub cache and retry."), 3L)
        finish_error(reason, 2L)
    })
if (length(notes)) writeLines(notes, "upstream-warnings.txt")
