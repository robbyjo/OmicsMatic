# Run the published artMS file interface on private copies of input tables.
options(stringsAsFactors = FALSE, warn = 1)

diagnose <- function(text, status) {
    writeLines(text, "diagnostic.txt")
    message(text)
    quit(save = "no", status = status)
}

quantify <- function() {
    argv <- commandArgs(trailingOnly = TRUE)
    if (length(argv)) .libPaths(c(argv[[1]], .libPaths()))
    pins <- c(artMS = "1.18.0", MSstats = "4.8.7")
    for (pkg in names(pins)) {
        if (!requireNamespace(pkg, quietly = TRUE) ||
                as.character(packageVersion(pkg)) != pins[[pkg]]) {
            diagnose(paste("Install", pkg, pins[[pkg]], "with its dependencies, then select its",
                           "R installation with --rscript and package library with --r-library."), 3L)
        }
    }
    for (pkg in c("yaml", "digest", "jsonlite")) {
        if (!requireNamespace(pkg, quietly = TRUE))
            diagnose(paste("Install", pkg, "in the R library selected for artMS."), 3L)
    }
    template <- system.file("extdata", "artms_config.yaml", package = "artMS", mustWork = TRUE)
    settings <- if (file.exists("requested.yaml")) "requested.yaml" else template
    cfg <- yaml::read_yaml(settings, eval.expr = FALSE)
    if (!isTRUE(as.logical(cfg$data$enabled)) || !isTRUE(as.logical(cfg$msstats$enabled)) ||
            !is.null(cfg$msstats$msstats_input) || isTRUE(as.logical(cfg$data$silac$enabled)))
        stop("Use an artMS label-free configuration with data and MSstats enabled and no precomputed msstats_input.")
    # Keep every analytical setting. Localize files and disable optional figures and annotations.
    cfg$files <- list(evidence = "evidence.txt", keys = "keys.txt", contrasts = "contrasts.txt",
                      output = "results/comparisons.txt")
    cfg$qc <- list(basic = 0L, extended = 0L, extendedSummary = 0L)
    cfg$data$sample_plots <- 0L
    cfg$output_extras$enabled <- 0L
    cfg$msstats$profilePlots <- "none"
    cfg$msstats$log_file_path <- NULL
    if (!dir.create("results")) stop("Cannot create artMS output directory.")
    yaml::write_yaml(cfg, "results/settings.yaml")
    notes <- character()
    capture_note <- function(w) {
        notes <<- unique(c(notes, conditionMessage(w)))
    }
    fit <- withCallingHandlers(artMS::artmsQuantification(
        yaml_config_file = "results/settings.yaml", data_object = FALSE,
        printTables = TRUE, printPDF = FALSE, display_msstats = FALSE,
        return_results_object = TRUE, verbose = TRUE), warning = capture_note)
    cmp <- fit$ComparisonResult
    if (!is.data.frame(cmp) || !nrow(cmp) ||
        !all(c("Protein", "Label", "log2FC", "pvalue", "adj.pvalue") %in% names(cmp)))
        stop("The original fit returned no usable comparison table. Inspect the run keys and contrast definitions.")
    if (!file.rename("evidence-mss.txt", "results/msstats-input.tsv"))
        stop("Missing original MSstats input table.")
    saveRDS(fit, "results/fit.rds")
    products <- list.files("results", full.names = TRUE)
    hashes <- vapply(products, function(f) digest::digest(file = f, algo = "sha256"), character(1))
    record <- list(artMS = as.character(packageVersion("artMS")), MSstats = as.character(packageVersion("MSstats")),
                   MSstatsConvert = as.character(packageVersion("MSstatsConvert")), R = R.version.string,
                   comparisons = nrow(cmp), tested = sum(is.finite(cmp$log2FC) & is.finite(cmp$pvalue)),
                   warnings = as.list(notes), sha256 = as.list(setNames(hashes, basename(products))))
    jsonlite::write_json(record, "results/runtime.json", auto_unbox = TRUE, pretty = TRUE)
}

tryCatch(quantify(), error = function(e) diagnose(conditionMessage(e), 2L))
