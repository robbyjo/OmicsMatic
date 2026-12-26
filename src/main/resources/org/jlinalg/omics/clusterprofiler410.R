# SPDX-License-Identifier: GPL-3.0-or-later
# Local adapter for the clusterProfiler 4.10.1 GSEA defaults.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
home <- normalizePath(args[1], winslash = "/", mustWork = TRUE)
dest <- normalizePath(args[3], winslash = "/", mustWork = TRUE)
path <- function(name) file.path(dest, name)
.libPaths(c(home, .Library), include.site = FALSE)
tryCatch({
    stopifnot(getRversion() == "4.3.3", .Machine$sizeof.pointer == 8L,
              nzchar(Sys.setlocale("LC_CTYPE", ".UTF-8")), l10n_info()[["UTF-8"]])
    pins <- c(jsonlite="2.0.0", BiocParallel="1.36.0", qvalue="2.34.0",
              fgsea="1.28.0", DOSE="3.28.2", clusterProfiler="4.10.1")
    for (p in names(pins)) {
        if (!requireNamespace(p, quietly=TRUE) ||
            as.character(packageVersion(p)) != pins[[p]] ||
            normalizePath(find.package(p)) != normalizePath(file.path(home, p)))
            stop("Check the sealed library for ", p, " ", pins[[p]])
    }
    options(mc.cores = 1L)
    BiocParallel::register(BiocParallel::SerialParam(), default = TRUE)
    stopifnot(BiocParallel::bpnworkers(BiocParallel::bpparam()) == 1L)
}, error = function(e) {
    writeLines(conditionMessage(e), path("dependency-error.txt"))
    quit(status = 3L)
})
req <- jsonlite::fromJSON(args[2])
stopifnot(identical(req$schema, "cp410-gsea-v1"))
groups <- if (req$paired) c("Resting", "Stimulated") else "ranked"
read <- function(name) read.delim(path(name), colClasses = "character", quote = "",
    comment.char = "", na.strings = character(), check.names = FALSE, fileEncoding = "UTF-8")
mapping <- read("memberships.tsv")
stopifnot(identical(names(mapping), c("term","gene")))
fields <- c("ID","Description","setSize","enrichmentScore","NES","pvalue","p.adjust",
            "qvalue","rank","leading_edge","core_enrichment")
report <- function(x, file) {
    for (col in names(x)) {
        if (is.double(x[[col]])) x[[col]] <- sprintf("%.17g", x[[col]])
    }
    write.table(x, path(file), sep="\t", row.names=FALSE, quote=FALSE, fileEncoding="UTF-8")
}
warn <- function(message) {
    cat(gsub("[\r\n]+", " ", message), "\n", file=path("upstream-warnings.txt"), append=TRUE, sep="")
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(as.integer(req$seed))
tables <- list()
for (group in groups) {
    frame <- read(paste0(group,".tsv"))
    ranking <- setNames(as.numeric(frame$statistic), frame$gene)
    stopifnot(all(is.finite(ranking)), !is.unsorted(-ranking))
    fit <- withCallingHandlers(
        clusterProfiler::GSEA(ranking, TERM2GENE=mapping),
        warning=function(w) warn(paste(group, conditionMessage(w))))
    if (is.null(fit)) stop(group, " returned NULL. Check ranked gene and membership overlap.")
    stopifnot(methods::is(fit, "gseaResult"), identical(fit@geneList, ranking))
    saveRDS(fit, path(paste0(group,".rds")))
    tab <- fit@result
    report(tab, paste0(group,"-result.tsv"))
    if (!nrow(tab)) {
        warn(paste(group, "returned no rows. Inspect overlap, gene set sizes and upstream warnings."))
        for (key in setdiff(fields, names(tab))) tab[[key]] <- character(0)
    }
    stopifnot(identical(names(tab), fields))
    tab$condition <- rep(group, nrow(tab))
    tables[[group]] <- tab
}
report(do.call(rbind, tables), "combined.tsv")
writeLines(capture.output(sessionInfo()), path("session.txt"))
