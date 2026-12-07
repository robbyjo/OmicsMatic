# SPDX-License-Identifier: GPL-3.0-or-later
# Invoke the original published R methods on an isolated human CellTypeDataset level.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 8L) stop("Expected CTD, level, mode, prepared, two window widths, MAGMA executable and input species")
ctd_file <- args[[1]]
level <- as.integer(args[[2]])
mode <- args[[3]]
prepared <- identical(args[[4]], "true")
up <- as.integer(args[[5]])
down <- as.integer(args[[6]])
binary <- normalizePath(args[[7]], mustWork = TRUE)
input_species <- args[[8]]
skip <- function(message) {
    writeLines(message, "missing-prerequisite.txt")
    quit(save = "no", status = 3L)
}
if (!requireNamespace("MAGMA.Celltyping", quietly = TRUE)) {
    skip("Install the original MAGMA.Celltyping 2.0.15 R package and its dependencies, or select the matching --r-library")
}
pkg <- utils::packageDescription("MAGMA.Celltyping")
if (as.character(pkg$Version) != "2.0.15") {
    skip(paste("Installed MAGMA.Celltyping is", pkg$Version, "and version 2.0.15 is required in --r-library"))
}
# find_install_dir() chooses the private, writable session cache before other locations.
Sys.setenv(R_USER_CACHE_DIR = file.path(tempdir(), "cache"))
cache <- tools::R_user_dir("MAGMA.Celltyping", which = "cache")
magma_dir <- file.path(cache, "magma_v1.10")
dir.create(magma_dir, showWarnings = FALSE, recursive = TRUE)
link <- file.path(magma_dir, "magma")
if (!file.symlink(binary, link)) stop("Could not stage the selected MAGMA executable")
located <- MAGMA.Celltyping:::magma_executable(check_exists = TRUE, version = "1.10")
if (length(located) != 1L || normalizePath(located) != binary) stop("Original package selected a different MAGMA executable")
magma_version <- MAGMA.Celltyping:::magma_installed_version(magma_x = located, as_package_version = FALSE)
if (length(magma_version) != 1L || unname(magma_version) != "v1.10") {
    skip("Select an unmodified private MAGMA v1.10 executable with --magma")
}
writeLines(c(paste("MAGMA.Celltyping", pkg$Version), paste("package-library", find.package("MAGMA.Celltyping")),
             paste("installed-source-revision", if (is.null(pkg$RemoteSha)) "unreported" else pkg$RemoteSha),
             paste("MAGMA", unname(magma_version)), R.version.string), "runtime-versions.txt")

original <- readRDS(ctd_file)
if (!is.list(original) || length(original) < level || !is.list(original[[level]])) {
    stop("The requested annotation level is absent from the supplied CellTypeDataset")
}
# calculate_celltype_associations indexes levels from one when summing tests.
# Retain the original annotation identity in 'input_level' and the unmodified level in 'level'.
ctd <- original[level]
if (is.null(ctd[[1]]$specificity) || is.null(colnames(ctd[[1]]$specificity))) {
    stop("Expected a named specificity matrix in the selected CellTypeDataset level")
}
notes <- character()
note <- function(x) {notes <<- unique(c(notes, x))}
run <- function() {
    if (!prepared) {
        ctd <- MAGMA.Celltyping::prepare_quantile_groups(ctd, input_species = input_species, output_species = "human",
                                                        standardise = TRUE, numberOfBins = 40)
    }
    needed <- c("specificity", "specificity_quantiles", if (mode != "linear") "specificity_deciles")
    absent <- setdiff(needed, names(ctd[[1]]))
    if (length(absent)) stop("Missing CTD matrices: ", paste(absent, collapse = ", "),
                             ". Provide the required prepared matrices or use --prepared-ctd false.")
    types <- colnames(ctd[[1]]$specificity)
    selected <- switch(mode, linear = c(linear = "Linear"), `top-decile` = c(top10 = "Top 10%"),
                       both = c(linear = "Linear", top10 = "Top 10%"))
    tables <- list()
    for (tag in names(selected)) {
        fit <- MAGMA.Celltyping::calculate_celltype_associations(
            ctd = ctd, ctd_levels = 1L, ctd_species = "human", gwas_sumstats_path = "original/gwas",
            analysis_name = tag, prepare_ctd = FALSE, upstream_kb = up, downstream_kb = down,
            EnrichmentMode = unname(selected[[tag]]), force_new = TRUE, version = "1.10")
        output <- fit[[1]]
        table <- output$results
        if (is.null(table) || !nrow(table) || !file.exists(output$results_path)) stop("No original ", tag, " result")
        omit <- setdiff(types, as.character(table$Celltype))
        if (length(omit)) note(paste("The original", tag, "analysis omitted", length(omit), "cell types:",
                                     paste(omit, collapse = ", "), ". Check duplicate labels, variance and gene overlap."))
        if (!file.exists(output$geneCovarFile) ||
            !file.copy(output$geneCovarFile, file.path("original", paste0(tag, "-gene-input.tsv")))) {
            stop("Missing original ", tag, " covariate or gene-set input")
        }
        table$input_level <- level
        utils::write.table(table, file.path("original",paste0(tag, "-results.tsv")), sep = "\t", quote = FALSE,
                           row.names = FALSE, na = "NA")
        tables[[tag]] <- table
    }
    table <- data.table::rbindlist(tables, use.names = TRUE, fill = TRUE)
    options(digits = 17)
    utils::write.table(table, "results.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
withCallingHandlers(run(), warning = function(w) {
    note(paste("Original R warning.", conditionMessage(w), "Inspect runtime.log and the fitted MAGMA files."))
})
for (path in list.files("original", pattern = "\\.log$", recursive = TRUE, full.names = TRUE)) {
    for (line in grep("warning", readLines(path, warn = FALSE), value = TRUE, ignore.case = TRUE)) {
        note(paste("Original MAGMA warning.", trimws(line), "See", path))
    }
}
if (length(notes)) writeLines(notes, "upstream-warnings.txt")
