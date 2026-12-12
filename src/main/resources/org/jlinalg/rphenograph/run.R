# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly = TRUE)
options(warn = 1)
report <- function(message, code) {
    writeLines(message, "source-error.txt", useBytes = TRUE)
    quit(status = code)
}
write_tsv <- function(table, file) {
    write.table(table, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA",
                fileEncoding = "UTF-8")
}
note <- function(message) {
    cat(message, "\n", file = "source-warnings.txt", sep = "", append = TRUE)
}

run <- function(path, k, seed, tables) {
    packages <- c("Rphenograph", "RANN", "igraph", "Rcpp", "ggplot2")
    missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
    if (length(missing)) report(paste("Install the R dependencies in a library visible to --rscript or --r-library:",
                                    paste(missing, collapse = ", ")), 3L)
    versions <- vapply(packages, function(p) as.character(packageVersion(p)), character(1))
    if (versions[["Rphenograph"]] != "0.99.1") {
        report("Select a library containing upstream Rphenograph 0.99.1 with --r-library.", 3L)
    }
    options(digits = 17L)
    first <- readLines(path, n = 1L, encoding = "UTF-8", warn = FALSE)
    if (length(first) != 1L) stop("Supply a nonempty matrix with an ID column and feature headers")
    columns <- strsplit(paste0(first, "\t."), "\t", fixed = TRUE)[[1L]]
    columns <- head(columns, -1L)
    cells <- read.delim(path, colClasses = "character", check.names = FALSE, quote = "", na.strings = NULL,
                        fill = FALSE, row.names = NULL, blank.lines.skip = FALSE, fileEncoding = "UTF-8")
    if (!identical(names(cells), columns) || ncol(cells) < 2L || any(!nzchar(names(cells))) || anyDuplicated(names(cells))) {
        stop("Supply a cell ID column and distinctly named feature columns in a tab-separated matrix")
    }
    ids <- cells[[1L]]
    if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Correct empty or duplicate cell IDs")
    if (k < 1L || k > nrow(cells) - 2L) stop("Choose k between 1 and the number of input cells minus two")
    features <- cells[-1L]
    x <- do.call(cbind, lapply(features, function(column) suppressWarnings(as.numeric(column))))
    if (!all(is.finite(x))) stop("Supply finite numerical values for every selected feature and cell")
    colnames(x) <- names(features)
    rownames(x) <- ids
    set.seed(seed)
    result <- withCallingHandlers(Rphenograph::Rphenograph(x, k = k), warning = function(w) {
        note(conditionMessage(w))
        invokeRestart("muffleWarning")
    })
    g <- result[[1L]]
    communities <- result[[2L]]
    modularity <- igraph::modularity(communities)
    if (igraph::vcount(g) == 0L || igraph::ecount(g) == 0L || length(modularity) != 1L || !is.finite(modularity)) {
        stop(sprintf("Unreportable original partition (vertices=%d, edges=%d, modularity=%s). Review feature values and k.",
                     igraph::vcount(g), igraph::ecount(g), paste(modularity, collapse = ",")))
    }
    # Upstream only names vertices that occur in a positive-weight edge. Names are input row numbers.
    index <- as.integer(igraph::V(g)$name)
    if (length(index) != igraph::vcount(g) || anyNA(index) || anyDuplicated(index) ||
        any(index < 1L | index > nrow(x))) stop("Unexpected original graph vertex names")
    label <- as.integer(igraph::membership(communities))
    if (length(label) != length(index)) stop("Original membership length differs from its graph")
    membership <- rep(NA_integer_, nrow(x))
    membership[index] <- label
    write_tsv(data.frame(cell = ids, cluster = membership), "membership.tsv")
    if (tables == "full") {
        endpoints <- igraph::ends(g, igraph::E(g), names = TRUE)
        weight <- igraph::edge_attr(g, "weight")
        if (length(weight) != nrow(endpoints) || any(!is.finite(weight))) stop("Unexpected original edge weights")
        write_tsv(data.frame(from = ids[as.integer(endpoints[, 1L])], to = ids[as.integer(endpoints[, 2L])],
                             weight = sprintf("%.17g", weight)), "edges.tsv")
        # Use the same RANN function and first-column removal as the original package.
        nn <- Rphenograph::find_neighbors(x, k = k + 1L)[, -1L, drop = FALSE]
        write_tsv(data.frame(cell = rep(ids, each = k), rank = rep(seq_len(k), times = length(ids)),
                             neighbor = ids[as.vector(t(nn))]), "neighbors.tsv")
    }
    absent <- sum(is.na(membership))
    if (absent > 0L) note(sprintf("%d input cells have no vertex in the original graph. Their cluster is NA.", absent))
    values <- c(cells = nrow(x), features = ncol(x), k = k, seed = seed, graph_vertices = length(index),
                edges = igraph::ecount(g), omitted_cells = absent, communities = length(unique(label)),
                modularity = sprintf("%.17g", modularity), r_version = as.character(getRversion()),
                versions)
    write_tsv(data.frame(metric = names(values), value = unname(values)), "summary.tsv")
    saveRDS(result, "model.rds")
}

tryCatch(run(args[[1L]], as.integer(args[[2L]]), as.integer(args[[3L]]), args[[4L]]),
         error = function(e) report(paste("Original Rphenograph failed.", conditionMessage(e),
                                          "Check the input matrix and k against the upstream function."), 2L))
