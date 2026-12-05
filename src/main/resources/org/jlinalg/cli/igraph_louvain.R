# Original R igraph 2.1.1 Louvain on a caller-supplied ordered, undirected graph.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 6L) stop("Expected edge file, vertex file, seed, resolutions, weight choice and library.")
if (nzchar(args[6L])) {
    library_dir <- args[6L]
    if (!file.exists(file.path(library_dir, "igraph", "DESCRIPTION"))) {
        message("Requested R library lacks igraph. Check --library.")
        quit(status = 3L)
    }
    .libPaths(c(library_dir, .libPaths()))
}
if (!requireNamespace("igraph", quietly = TRUE) || as.character(utils::packageVersion("igraph")) != "2.1.1") {
    message("Original igraph 2.1.1 is required. Check .libPaths() and the R installation.")
    quit(status = 3L)
}

read_graph_table <- function(path, required) {
    input <- read.delim(path, header = TRUE, sep = "\t", quote = "", colClasses = "character",
                        row.names = NULL, check.names = FALSE, comment.char = "", fill = FALSE,
                        na.strings = character(), blank.lines.skip = FALSE, fileEncoding = "UTF-8")
    if (anyDuplicated(names(input)) || !identical(head(names(input), length(required)), required)) {
        stop("Columns must have unique names and start with ", paste(required, collapse = ", "), ".")
    }
    # Encoded names are opaque keys: splitting or decoding them would lose TSV record boundaries.
    # Only a standalone missing-value escape is passed through as an R NA.
    for (key in required) input[[key]][input[[key]] == "\\N"] <- NA_character_
    input
}
run <- function() {
    ed <- read_graph_table(args[1L], c("from", "to"))
    vertices <- if (nzchar(args[2L])) read_graph_table(args[2L], "name")[, "name", drop = FALSE] else NULL
    seed <- as.integer(args[3L])
    resolutions <- as.numeric(strsplit(args[4L], ",", fixed = TRUE)[[1L]])
    if (is.na(seed) || !length(resolutions) || any(!is.finite(resolutions)) || any(resolutions < 0)) {
        stop("Supply a valid R integer seed and finite nonnegative resolutions.")
    }
    graph <- igraph::graph_from_data_frame(ed[, c("from", "to"), drop = FALSE],
                                          directed = FALSE, vertices = vertices)
    choice <- args[5L]
    column <- if (choice == "auto") intersect("weight", names(ed)) else if (choice == "none") character() else choice
    weights <- NULL
    if (length(column)) {
        if (!column %in% names(ed)[-(1:2)]) stop("Missing edge weight column: ", column)
        weights <- suppressWarnings(as.numeric(ed[[column]]))
        if (any(!is.finite(weights))) stop("Edge weights must contain finite numbers.")
    }
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    if (!dir.create("results")) stop("Could not create the new result directory.")
    memberships <- file("results/membership.tsv", "wb")
    on.exit(close(memberships), add = TRUE)
    summaries <- file("results/summary.tsv", "wb")
    on.exit(close(summaries), add = TRUE)
    writeLines("run\tresolution\tvertex\tcommunity", memberships, useBytes = TRUE)
    writeLines("run\tresolution\tvertices\tedges\tcommunities\tmodularity", summaries, useBytes = TRUE)
    vertex_names <- igraph::vertex_attr(graph, "name")
    for (i in seq_along(resolutions)) {
        resolution <- resolutions[i]
        partition <- igraph::cluster_louvain(graph, weights = weights, resolution = resolution)
        membership <- as.integer(igraph::membership(partition))
        stopifnot(length(membership) == igraph::vcount(graph))
        label <- sprintf("%.17g", resolution)
        if (length(membership)) writeLines(paste(i, label, vertex_names, membership, sep = "\t"),
                                          memberships, useBytes = TRUE)
        writeLines(paste(i, label, igraph::vcount(graph), igraph::ecount(graph),
                         length(unique(membership)), sprintf("%.17g", igraph::modularity(partition)),
                         sep = "\t"), summaries, useBytes = TRUE)
    }
}
tryCatch(run(), error = function(e) { message(conditionMessage(e)); quit(status = 2L) })
