# Independently read the published tables and run archived R igraph operations.
# Run 'workbook' with readxl, then 'brain' / 'liver' with the stated igraph.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 3L) stop("Usage: study_original.R workbook|brain|liver ORIGINAL_DATA_DIR NEW_RESULT_DIR")
mode <- args[[1]]
inputs <- args[[2]]
out <- args[[3]]
if (file.exists(out) || !dir.create(out)) stop("Provide a new output directory.")

if (mode == "workbook") {
    if (!requireNamespace("readxl", quietly = TRUE)) stop("Install readxl or select an R with readxl to read Figure 4d.")
    book <- file.path(inputs, "41588_2025_2407_MOESM8_ESM.xlsx")
    values <- readxl::read_excel(book, sheet = "Fig. 4d",
                                 col_types = c("text", "text", "numeric", "text", "numeric", "numeric"))
    cols <- c("TF", "target", "importance", "names", "logfoldchanges", "pvals_adj")
    stopifnot(identical(names(values), cols), !anyNA(values), all(values$target == values$names))
    saveRDS(as.data.frame(values), file.path(out, "fig4d.rds"), version = 2)
    writeLines(capture.output(sessionInfo()), file.path(out, "R-session.txt"))
    quit(status = 0)
}

expected <- switch(mode, brain = "1.2.7", liver = "2.0.3", stop("Expected workbook, brain or liver."))
if (!requireNamespace("igraph", quietly = TRUE) || as.character(packageVersion("igraph")) != expected)
    stop(paste("Required action: select R with the exact igraph", expected, "release."))

write_fields <- function(data, file) {
    # The public names are simple text. Reject other text rather than writing ambiguous TSV.
    format_field <- function(column) {
        if (is.double(column)) return(ifelse(is.na(column), NA_character_, sprintf("%.17g", column)))
        chars <- as.character(column)
        if (any(grepl("[\t\r\n\\\\]", chars), na.rm = TRUE)) stop("Ambiguous text in original output")
        chars
    }
    projected <- as.data.frame(lapply(data, format_field), stringsAsFactors = FALSE, check.names = FALSE)
    write.table(projected, file, quote = FALSE, row.names = FALSE, sep = "\t", na = "\\N", fileEncoding = "UTF-8")
}

export <- function(graph, path) {
    if (!dir.create(path)) stop("Original output directory already exists")
    vertices <- igraph::as_data_frame(graph, what = "vertices")
    edges <- igraph::as_data_frame(graph, what = "edges")
    if ("type" %in% names(vertices)) vertices <- vertices[, c("name", "type"), drop = FALSE]
    degrees <- data.frame(name = igraph::V(graph)$name, check.names = FALSE, stringsAsFactors = FALSE)
    for (direction in c("in", "out", "all"))
        degrees[[direction]] <- as.integer(igraph::degree(graph, mode = direction, loops = TRUE))
    write_fields(vertices, file.path(path, "vertices.tsv"))
    write_fields(edges, file.path(path, "edges.tsv"))
    write_fields(degrees, file.path(path, "degree.tsv"))
    saveRDS(graph, file.path(path, "graph.rds"), version = 2)
}

if (mode == "brain") {
    table <- read.delim(file.path(inputs, "41586_2023_6818_MOESM12_ESM.txt"), check.names = FALSE,
                        stringsAsFactors = FALSE, colClasses = "character", na.strings = character())
    groups <- grep("_(Ex|Inh)$", names(table), value = TRUE)
    stopifnot(length(groups) == 24L, !anyDuplicated(table$gene))
    numeric_correlation <- function(field) {
        if (!all(grepl("^[0-9]+ \\([-+]?[0-9]+(\\.[0-9]+)?\\)$", field))) stop("Invalid rank and correlation")
        as.numeric(sub("^.*\\(([^()]*)\\)$", "\\1", field))
    }
    r <- vapply(table[, groups, drop = FALSE], numeric_correlation, numeric(nrow(table)))
    stopifnot(all(is.finite(r)), all(abs(r) <= 1))
    rownames(r) <- table$gene
    graph <- igraph::graph_from_incidence_matrix(1 + r, directed = FALSE, weighted = TRUE)
    w <- igraph::E(graph)$weight
    export(igraph::delete_edges(graph, igraph::E(graph)[w < 1.3]), file.path(out, "inclusive"))
    export(igraph::delete_edges(graph, igraph::E(graph)[w <= 1.3]), file.path(out, "strict"))
} else {
    table <- readRDS(file.path(inputs, "fig4d.rds"))
    edges <- table[, c("TF", "target", "importance")]
    attributes <- unique(table[, c("names", "logfoldchanges", "pvals_adj")])
    stopifnot(!anyDuplicated(attributes$names))
    ids <- unique(c(edges$TF, edges$target))
    attr_index <- match(ids, attributes$names)
    vertices <- data.frame(name = ids, logfoldchanges = attributes$logfoldchanges[attr_index],
                           pvals_adj = attributes$pvals_adj[attr_index], stringsAsFactors = FALSE)
    export(igraph::graph_from_data_frame(edges, directed = TRUE, vertices = vertices), file.path(out, "directed"))
}
writeLines(capture.output(sessionInfo()), file.path(out, "R-session.txt"))
