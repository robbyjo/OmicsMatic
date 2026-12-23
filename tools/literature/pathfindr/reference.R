#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Re-evaluate supplied statistics and raw scored subnetworks with the original
# pathfindR 1.6.4 R functions. Search and the HTML reports are separate stages.
# CRAN pathfindR_1.6.4.tar.gz SHA-256
# fe48e9389c67a0279ec16fb54cf19f5572b02d503d4b945fcd7d4cced9301590

args <- commandArgs(trailingOnly = TRUE)
if (!length(args) %in% 13:14) {
  stop(paste("Supply SOURCEDIR INPUT PIN GMT NETWORKS NEW_OUT MIN_SIZE MAX_SIZE",
             "QUANTILE MIN_SIG_FRACTION P_THRESHOLD ADJUST ENRICHMENT_THRESHOLD [ALIASES]"))
}
options(warn = 1L, digits = 17L, stringsAsFactors = FALSE)
stopifnot(Sys.setlocale("LC_COLLATE", "C") == "C")
source_dir <- normalizePath(args[1], mustWork = TRUE)
pin <- normalizePath(args[3], mustWork = TRUE)
out <- args[6]
if (file.exists(out)) stop("Choose a new output directory")
sizes <- as.numeric(args[7:8])
quant <- as.numeric(args[9])
fraction <- as.numeric(args[10])
p_threshold <- as.numeric(args[11])
methods_allowed <- c("bonferroni", "holm", "hochberg", "BH", "fdr", "BY", "none")
method <- methods_allowed[match(tolower(args[12]), tolower(methods_allowed))]
threshold <- as.numeric(args[13])
stopifnot(all(is.finite(sizes)), all(sizes == floor(sizes)), sizes[1] >= 0,
          sizes[1] <= sizes[2], is.finite(quant), is.finite(fraction),
          is.finite(p_threshold), !is.na(method), is.finite(threshold))

read_tsv <- function(path) {
  utils::read.delim(path, header = TRUE, quote = "", comment.char = "",
                    check.names = FALSE, stringsAsFactors = FALSE, fill = FALSE,
                    na.strings = character(), colClasses = "character", fileEncoding = "UTF-8")
}
write_tsv <- function(frame, name) {
  for (key in names(frame)) {
    field <- frame[[key]]
    if (is.numeric(field)) frame[[key]] <- sprintf("%.17g", field)
  }
  utils::write.table(frame, file.path(out, name), sep = "\t", na = "NA",
                     quote = FALSE, row.names = FALSE, fileEncoding = "UTF-8")
}

# Supply only the two columns used by the original alias query. Preserve the
# database row order, since pathfindR chooses among aliases in reverse order.
use_aliases <- length(args) == 14L
if (use_aliases) {
  alias_rows <- read_tsv(args[14])
  if (identical(names(alias_rows), c("alias", "symbol"))) names(alias_rows)[1] <- "alias_symbol"
  stopifnot(identical(names(alias_rows), c("alias_symbol", "symbol")), nrow(alias_rows) > 0L)
  message("Alias lookup uses supplied alias_symbol and symbol rows.")
} else {
  message("Alias conversion disabled.")
}

# Evaluate unmodified files together in a private environment. Resolve qualified
# intra-package calls there as well, even if a different pathfindR is installed.
# Only the explicit alias-table option supplies the database query result.
pf <- new.env(parent = baseenv())
pf[["::"]] <- function(pkg, name) {
  package <- as.character(substitute(pkg))
  item <- as.character(substitute(name))
  if (package == "pathfindR") return(get(item, envir = pf, inherits = FALSE))
  if (use_aliases && package == "org.Hs.eg.db" && item == "org.Hs.eg_dbconn")
    return(function() alias_rows)
  if (use_aliases && package == "DBI" && item == "dbGetQuery") {
    return(function(connection, query) {
      stopifnot(identical(query, "SELECT * FROM alias, gene_info WHERE alias._id == gene_info._id;"))
      connection
    })
  }
  if (!package %in% c("base", "stats", "utils")) stop("Unexpected package call to ", package)
  getExportedValue(package, item)
}
files <- file.path(source_dir, c("core_functions.R", "active_snw_functions.R", "enrichment_functions.R"))
checksums <- c("3635bda408479ff7cc0623798f71fdbc", "3457c17d71802ed1a2d764228540f220",
               "bb1a0c50715b7fd3ced1255009df1f46")
if (!identical(unname(tools::md5sum(files)), checksums))
  stop("Check the byte-for-byte original R files from the pinned pathfindR 1.6.4 archive")
for (path in files) sys.source(path, envir = pf)
stopifnot(identical(pf[["::"]](pathfindR, hyperg_test), pf$hyperg_test))

input <- read_tsv(args[2])
stopifnot(identical(names(input), c("Gene.symbol", "logFC", "adj.P.Val")))
input$logFC <- as.numeric(input$logFC)
input$adj.P.Val <- as.numeric(input$adj.P.Val)
stopifnot(all(is.finite(input$logFC)))
pf$input_testing(input, p_threshold)
processed <- pf$input_processing(input, p_threshold, pin, convert2alias = use_aliases)

gmt <- strsplit(readLines(args[4], encoding = "UTF-8", warn = FALSE), "\t", fixed = TRUE)
stopifnot(length(gmt) > 0L, all(lengths(gmt) >= 3L))
ids <- vapply(gmt, "[[", "", 1L)
stopifnot(!anyDuplicated(ids), all(nzchar(ids)))
descriptions <- setNames(vapply(gmt, "[[", "", 2L), ids)
genes <- setNames(lapply(gmt, function(x) x[-(1:2)]), ids)
sets <- pf$fetch_gene_set("Custom", sizes[1], sizes[2], genes, descriptions)

networks <- read_tsv(args[5])
stopifnot(identical(names(networks), c("iteration", "score", "genes")), nrow(networks) > 0L,
          all(grepl("^[1-9][0-9]*$", networks$iteration)))
index <- as.integer(networks$iteration)
stopifnot(!anyNA(index), !is.unsorted(index), identical(unique(index), seq_along(unique(index))))

# filterActiveSnws expects one unaltered score followed by space-separated IDs.
filter_iteration <- function(x) {
  file <- tempfile(pattern = "pf-reference-")
  on.exit(unlink(file))
  if (any(x$score == "NA")) {
    stopifnot(nrow(x) == 1L, x$genes == "NA")
    lines <- character()
  } else {
    stopifnot(all(is.finite(as.numeric(x$score))), all(nzchar(x$genes)))
    members <- chartr(",", " ", x$genes)
    members <- gsub("%25", "%", gsub("%2C", ",", members, fixed = TRUE), fixed = TRUE)
    lines <- paste(x$score, members)
  }
  writeLines(lines, file)
  pf$filterActiveSnws(file, processed$GENE, score_quan_thr = quant, sig_gene_thr = fraction)
}

iteration_rows <- list()
retained_rows <- list()
for (i in unique(index)) {
  filtered <- filter_iteration(networks[index == i, , drop = FALSE])
  if (!length(filtered$subnetworks)) next
  retained_rows[[length(retained_rows) + 1L]] <- data.frame(
    iteration = i, score = filtered$scores,
    genes = vapply(filtered$subnetworks, paste, "", collapse = ","))
  if (!length(sets$genes_by_term)) next
  hits <- pf$enrichment_analyses(filtered$subnetworks, processed$GENE, pin,
                                 sets$genes_by_term, sets$term_descriptions,
                                 method, threshold, list_active_snw_genes = TRUE)
  if (!is.null(hits)) iteration_rows[[length(iteration_rows) + 1L]] <- cbind(iteration = i, hits)
}

empty <- function(fields) as.data.frame(setNames(rep(list(character()), length(fields)), fields))
filtered_table <- if (length(retained_rows)) do.call(rbind, retained_rows) else
  empty(c("iteration", "score", "genes"))
iteration_names <- c("iteration", "ID", "Term_Description", "Fold_Enrichment",
                     "p_value", "adj_p", "non_Signif_Snw_Genes", "support")
summary_names <- c("ID", "Term_Description", "Fold_Enrichment", "occurrence", "support",
                   "lowest_p", "highest_p", "non_Signif_Snw_Genes", "Up_regulated", "Down_regulated")
if (length(iteration_rows)) {
  combined <- do.call(rbind, iteration_rows)
  aggregate_rows <- pf$summarize_enrichment_results(combined[, -1, drop = FALSE], TRUE)
  annotated <- pf$annotate_term_genes(aggregate_rows, processed, sets$genes_by_term)
  status <- "enriched"
} else {
  warning("No enriched terms. Inspect mapped genes, eligible terms, subnetworks and thresholds.")
  combined <- empty(iteration_names)
  annotated <- empty(summary_names)
  status <- "no_enrichment"
}
stopifnot(dir.create(out, recursive = TRUE))
write_tsv(processed, "processed.tsv")
write_tsv(filtered_table, "filtered.tsv")
write_tsv(combined[, iteration_names, drop = FALSE], "iterations.tsv")
write_tsv(annotated[, summary_names, drop = FALSE], "summary.tsv")
write_tsv(data.frame(status = status, iterations = length(unique(index)),
                     retained = nrow(filtered_table), summary_rows = nrow(annotated)), "status.tsv")
