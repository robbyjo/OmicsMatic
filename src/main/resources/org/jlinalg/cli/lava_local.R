# SPDX-License-Identifier: GPL-3.0-or-later
# Calls the installed LAVA public API. This driver contains no LAVA implementation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 13)
info <- args[1]; overlap <- args[2]; reference <- args[3]; locus_file <- args[4]
phenotypes <- if (nzchar(args[5])) strsplit(args[5], ",", fixed = TRUE)[[1]] else NULL
mode <- args[6]; gate <- as.numeric(args[7]); seed <- as.integer(args[8])
adaptive <- args[9]; library_path <- args[10]; base <- args[11]; out <- args[12]; caller <- args[13]
setwd(caller)
if (nzchar(library_path)) .libPaths(c(library_path, .libPaths()))
vec <- function(x) if (is.null(x)) NA else x
write_tsv <- function(x, path) {
    write.table(x, file.path(out, path), sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
if (!requireNamespace("LAVA", quietly = TRUE) || as.character(utils::packageVersion("LAVA")) != "0.1.0") {
    writeLines("LAVA 0.1.0 is unavailable. Select an Rscript and library containing the pinned package and its dependencies.",
               file.path(out, "runtime-unavailable.txt"))
    quit(status = 3L)
}
desc <- utils::packageDescription("LAVA")
if (!is.null(desc$RemoteSha) && desc$RemoteSha != "6f993a3ca3a3708e6237bd2835449282ee65b901") {
    writeLines("Installed LAVA RemoteSha differs from the required v0.1.0 source.", file.path(out, "runtime-unavailable.txt"))
    quit(status = 3L)
}
runtime <- c(R = R.version.string, LAVA = desc$Version, LAVA_library = find.package("LAVA"),
             RemoteSha = if (is.null(desc$RemoteSha)) "not recorded in package DESCRIPTION" else desc$RemoteSha)
write_tsv(data.frame(component = names(runtime), value = unname(runtime)), "runtime.tsv")
set.seed(seed)
loci <- LAVA::read.loci(locus_file)
if (!nrow(loci)) stop("No loci in the supplied locus file.")
input <- LAVA::process.input(input.info.file = info, ref.prefix = reference,
                             sample.overlap.file = if (nzchar(overlap)) overlap else NULL,
                             phenos = phenotypes, input.dir = if (nzchar(base)) base else NULL)
if (is.null(input)) stop("LAVA returned no processed input.")
write_tsv(data.frame(phenotype = input$info$phenotype, path = normalizePath(input$info$filename)), "summary-inputs.tsv")

# Different loci may retain different binary traits and therefore different univariate columns.
univariate <- list()
bivariate <- list()
statuses <- list()
problems <- character()
add_problem <- function(id, message) {
    problems <<- c(problems, sprintf("Locus %s: %s", id, message))
}
for (i in seq_len(nrow(loci))) {
    loc <- loci[i, , drop = FALSE]
    prefix <- data.frame(locus = loc$LOC, chr = vec(loc$CHR), start = vec(loc$START), stop = vec(loc$STOP),
                         n.snps = NA_integer_, n.pcs = NA_integer_)
    status <- "no-testable-locus"
    reason <- ""
    n_univ <- 0L; n_bivar <- 0L
    tryCatch(withCallingHandlers({
        obj <- LAVA::process.locus(loc, input)
        if (!is.null(obj)) {
            prefix$n.snps <- obj$n.snps; prefix$n.pcs <- obj$K
            settings <- if (adaptive == "none") list(adap.thresh = NULL) else list()
            if (mode == "screened") {
                fit <- do.call(LAVA::run.univ.bivar, c(list(locus = obj, univ.thresh = gate), settings))
                if (is.null(fit)) stop("LAVA returned no univariate/bivariate analysis object.")
                u <- fit$univ; b <- fit$bivar
            } else {
                u <- LAVA::run.univ(obj)
                b <- if (mode == "all" && length(obj$phenos) >= 2) {
                    do.call(LAVA::run.bivar, c(list(locus = obj), settings))
                } else NULL
            }
            if (is.null(u) || !nrow(u)) stop("LAVA returned no univariate estimates for a processed locus.")
            if (!all(c("phen", "h2.obs", "p") %in% names(u))) stop("Unexpected original univariate table columns.")
            n_univ <- nrow(u)
            univariate[[length(univariate) + 1L]] <- cbind(prefix[rep(1L, n_univ), , drop = FALSE], u)
            if (!is.null(b) && nrow(b)) {
                if (!all(c("phen1", "phen2", "rho", "p") %in% names(b))) stop("Unexpected original bivariate table columns.")
                n_bivar <- nrow(b)
                bivariate[[length(bivariate) + 1L]] <- cbind(prefix[rep(1L, n_bivar), , drop = FALSE], b)
                if (anyNA(b$rho) || anyNA(b$p)) add_problem(loc$LOC, "LAVA returned undefined bivariate estimates or P values. Inspect the original rows and analysis log.")
            }
            status <- if (mode == "univariate" || n_bivar > 0L) "completed" else "no-bivariate-pairs"
            if (status == "no-bivariate-pairs") reason <- "No eligible phenotype pair from the selected analysis."
        } else reason <- "Original locus processing returned NULL. Check SNP overlap, retained PCs and phenotype data in lava.log."
    }, warning = function(w) {
        add_problem(loc$LOC, conditionMessage(w))
    }), error = function(e) {
        status <<- "analysis-error"
        reason <<- conditionMessage(e)
    })
    if (status != "completed") add_problem(loc$LOC, reason)
    statuses[[i]] <- cbind(prefix, status = status, univariate_rows = n_univ, bivariate_rows = n_bivar,
                           detail = gsub("[\r\n\t]", " ", reason))
}
combine <- function(tables, heads) {
    if (length(tables)) return(data.table::rbindlist(tables, use.names = TRUE, fill = TRUE))
    as.data.frame(setNames(replicate(length(heads), character(), simplify = FALSE), heads))
}
axis <- c("locus", "chr", "start", "stop", "n.snps", "n.pcs")
write_tsv(combine(univariate, c(axis, "phen", "h2.obs", "p")), "univariate.tsv")
write_tsv(combine(bivariate, c(axis, "phen1", "phen2", "rho", "rho.lower", "rho.upper",
                             "r2", "r2.lower", "r2.upper", "p")), "bivariate.tsv")
status_table <- do.call(rbind, statuses)
write_tsv(status_table, "loci.tsv")
if (length(problems)) writeLines(unique(problems), file.path(out, "source-warnings.txt"))
if (any(status_table$status == "analysis-error")) quit(status = 2L)
