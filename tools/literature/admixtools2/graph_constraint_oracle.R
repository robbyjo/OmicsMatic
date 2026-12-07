#!/usr/bin/env Rscript
# Produce independent expectations using the original historical R package.
suppressPackageStartupMessages(library(admixtools))
args <- commandArgs(trailingOnly=TRUE)
if (length(args) < 2L) stop("Use examples OUTPUT or table OUTPUT FILES.tsv")
if (!identical(as.character(packageVersion("admixtools")), "2.0.0")) stop("Install the pinned historical release")
out <- args[2]
if (!dir.create(out)) stop("Select a new output directory")
tsv <- function(x, path) write.table(x, path, sep="\t", row.names=FALSE, quote=FALSE)
as_graph <- function(x) {
    if (inherits(x, "igraph")) return(x)
    igraph::graph_from_data_frame(x[, c("from","to")], directed=TRUE)
}
emit <- function(label, graph, bounds) {
    directory <- file.path(out, label)
    if (!dir.create(directory)) stop("Expected a unique graph name")
    edges <- igraph::as_data_frame(graph, what="edges")[, c("from","to")]
    tsv(edges, file.path(directory, "graph.tsv"))
    tsv(bounds, file.path(directory, "bounds.tsv"))
    depths <- admixtools::summarize_numadmix(graph)
    tsv(depths, file.path(directory, "depths.tsv"))
    data.frame(case=label, edges=nrow(edges), leaves=nrow(depths),
               satisfies=admixtools::satisfies_numadmix(graph, bounds),
               unmatched=sum(!bounds$pop %in% depths$pop))
}
if (args[1] == "examples") {
    graphs <- c(list(as_graph(example_graph)), lapply(example_opt$graph, as_graph))
    cases <- lapply(seq_along(graphs), function(i) {
        g <- graphs[[i]]
        leaves <- admixtools::summarize_numadmix(g)
        # Alternate an open lower and upper bound; every second case also
        # requires one additional event above a tip. The unknown tip tests
        # the historical left join and the native diagnostic.
        bounds <- data.frame(pop=c(leaves$pop[1:2], "__absent__"),
                             min=c(NA, leaves$nadmix[2] + as.integer(i %% 2L == 0), 0),
                             max=c(leaves$nadmix[1], NA, 0))
        label <- if (i == 1L) "example_graph" else sprintf("example_opt_%03d", i-1L)
        emit(label, g, bounds)
    })
} else if (args[1] == "table" && length(args) == 3L) {
    inputs <- read.delim(args[3], colClasses="character", check.names=FALSE)
    if (!all(c("label","graph","bounds") %in% names(inputs)) || !nrow(inputs) ||
        any(!grepl("^[A-Za-z0-9_-]+$", inputs$label))) stop("Expected named graph and bounds paths")
    cases <- lapply(seq_len(nrow(inputs)), function(i) {
        graph <- as_graph(read.delim(inputs$graph[i]))
        bounds <- if (inputs$bounds[i] == "-") data.frame(pop=character(),min=numeric(),max=numeric()) else
            read.delim(inputs$bounds[i])
        emit(inputs$label[i], graph, bounds)
    })
} else stop("Unknown oracle mode")
tsv(do.call(rbind, cases), file.path(out, "cases.tsv"))
