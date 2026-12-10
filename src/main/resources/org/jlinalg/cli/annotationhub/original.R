# SPDX-License-Identifier: GPL-3.0-or-later
a <- commandArgs(TRUE)
if (length(a) != 12L) stop("Invalid application/bridge argument count")
operation <- a[1]; version <- a[2]; cache_dir <- a[4]
offline <- identical(a[5], "true"); destination <- a[12]
if (nzchar(a[3])) .libPaths(c(a[3], .libPaths()))
skip <- function(msg) { message("SKIP3. ", msg); quit(save = "no", status = 3L) }
fail <- function(msg) { message("FAIL2. ", msg); quit(save = "no", status = 2L) }
for (pkg in c("AnnotationHub", "BiocFileCache", "BiocGenerics", "S4Vectors")) {
    if (!requireNamespace(pkg, quietly = TRUE)) skip(paste("Cannot load", pkg, "and its dependencies in this R library."))
}
observed <- as.character(packageVersion("AnnotationHub"))
if (observed != version) skip(paste("Requested AnnotationHub", version, "but found", observed, ". Select the matching Rscript and library."))
suppressPackageStartupMessages(library(AnnotationHub))
notes <- character()
note <- function(s) notes <<- unique(c(notes, gsub("[\r\n\t]+", " ", s)))
write_tsv <- function(x, name) {
    write.table(x, file.path(destination, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "")
}
open_error <- function(e) {
    msg <- conditionMessage(e)
    if (grepl("corrupt|multiple entries|malformed|not a database", msg, ignore.case = TRUE))
        fail(paste(msg, "Inspect the cache or restore a consistent copy to a separate directory."))
    skip(paste(msg, "Check network access and cache permissions, or restore a populated cache before using --offline true."))
}
run <- function() {
    hub <- tryCatch(AnnotationHub::AnnotationHub(cache = cache_dir, localHub = offline), error = open_error)
    actual_offline <- isLocalHub(hub)
    if (!offline && actual_offline) note("Original AnnotationHub fell back to localHub. Only previously cached resources are visible.")
    if (nzchar(a[6])) {
        tryCatch(snapshotDate(hub) <- a[6], error = function(e)
            fail(paste(conditionMessage(e), "Choose a date supported by this Bioconductor release and catalog.")))
    }
    selected <- hub
    if (operation == "query-original") {
        if (nzchar(a[7])) {
            patterns <- readLines(a[7], warn = FALSE)
            selected <- AnnotationHub::query(selected, patterns[nzchar(trimws(patterns))])
        }
        filters <- c(species = a[8], genome = a[9], rdataclass = a[10])
        for (key in names(filters)[nzchar(filters)]) {
            vals <- switch(key, species = selected$species, genome = selected$genome, rdataclass = selected$rdataclass)
            selected <- selected[which(!is.na(vals) & vals == filters[[key]])]
        }
    } else {
        if (!a[11] %in% names(hub)) {
            if (actual_offline) skip(paste(a[11], "is unavailable offline. Populate this release's cache online or check the accession and snapshot."))
            fail(paste(a[11], "is absent at this snapshot. Check the accession using query-original."))
        }
        selected <- hub[a[11]]
    }
    ids <- names(selected)
    if (length(ids)) {
        records <- data.frame(id = ids, title = selected$title, dataprovider = selected$dataprovider,
            species = selected$species, genome = selected$genome, rdataclass = selected$rdataclass,
            rdatadateadded = as.character(selected$rdatadateadded), rdatapath = selected$rdatapath,
            stringsAsFactors = FALSE)
    } else {
        fields <- c("id","title","dataprovider","species","genome","rdataclass","rdatadateadded","rdatapath")
        records <- as.data.frame(setNames(rep(list(character()), length(fields)), fields), stringsAsFactors = FALSE)
        note("No resources matched the selected query, snapshot and cache mode.")
    }
    records[] <- lapply(records, function(x) gsub("[\r\n\t]+", " ", as.character(x)))
    write_tsv(records, "records.tsv")
    dispatched <- ""
    organism_value <- organism_generic <- organism_method <- ""
    if (operation == "fetch-original") {
        if (records$rdataclass[1] == "EnsDb") {
            if (!requireNamespace("ensembldb", quietly = TRUE)) skip("Install ensembldb for this Bioconductor release to open the EnsDb resource.")
            obj <- tryCatch(selected[[1L]], error = function(e)
                skip(paste(conditionMessage(e), "Check remote access, the cached resource and the ensembldb installation.")))
            if (!methods::is(obj, "EnsDb")) fail("The EnsDb record returned a different object type. Check the cached resource and metadata.")
            dispatched <- class(obj)[1L]
            generic <- methods::getGeneric("organism", where = asNamespace("BiocGenerics"))
            method <- methods::selectMethod("organism", dispatched, fdef = generic, optional = TRUE)
            if (is.null(method)) {
                note("No organism method is available for this EnsDb. The resource bytes remain available.")
            } else {
                organism_value <- as.character(BiocGenerics::organism(obj))
                organism_generic <- generic@package
                organism_method <- environmentName(environment(method))
            }
        }
        path <- tryCatch(AnnotationHub::cache(selected), error = function(e)
            skip(paste(conditionMessage(e), "Check remote access or restore the corresponding cached file.")))
        if (length(path) != 1L || is.na(path) || !file.exists(path))
            skip("Original cache returned no single readable resource. Repopulate the cache and retry.")
        output <- file.path(destination, if (dispatched == "EnsDb") "resource.sqlite" else "resource.bin")
        if (!file.copy(unname(path), output) || file.info(path)$size != file.info(output)$size ||
            !identical(unname(tools::md5sum(path)), unname(tools::md5sum(output))))
            fail("Copy of original resource did not verify. Check free disk space and cache integrity.")
    }
    keys <- c("R","AnnotationHub","BiocFileCache","BiocGenerics","snapshot","effective_offline","catalog_size","matched","dispatched_class","organism","organism_generic_package","organism_method_package")
    vals <- c(R.version.string, observed, as.character(packageVersion("BiocFileCache")), as.character(packageVersion("BiocGenerics")),
        as.character(snapshotDate(hub)), as.character(actual_offline), as.character(length(hub)), as.character(nrow(records)), dispatched, organism_value, organism_generic, organism_method)
    write_tsv(data.frame(key = keys, value = vals), "settings.tsv")
}
tryCatch(withCallingHandlers(run(), warning = function(w) note(conditionMessage(w))), error = function(e) fail(conditionMessage(e)))
if (length(notes)) writeLines(notes, file.path(destination, "source-warnings.txt"))
