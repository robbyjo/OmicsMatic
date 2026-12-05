# Create independent original-R comparisons for the archived igraph 2.1.1 release.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, !file.exists(args[2L]))
.libPaths(c(args[1L], .libPaths()))
stopifnot(as.character(packageVersion("igraph")) == "2.1.1")
dir.create(args[2L], mode = "0700")
setwd(args[2L])
table_out <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE, na = "\\N", eol = "\n")
options(digits = 17)
compare_case <- function(name, edges, vertices, weighting, seed, resolutions) {
    dir.create(name)
    table_out(edges, file.path(name, "edges.tsv"))
    table_out(vertices, file.path(name, "vertices.tsv"))
    g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = vertices)
    w <- switch(weighting, auto = NULL, none = NA, edges[[weighting]])
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    all_members <- all_summaries <- list()
    for (i in seq_along(resolutions)) {
        z <- igraph::cluster_louvain(g, weights = w, resolution = resolutions[i])
        label <- sprintf("%.17g", resolutions[i])
        m <- igraph::membership(z)
        all_members[[i]] <- data.frame(run = i, resolution = label, vertex = igraph::V(g)$name,
                                       community = as.integer(m))
        all_summaries[[i]] <- data.frame(run = i, resolution = label, vertices = igraph::vcount(g),
            edges = igraph::ecount(g), communities = length(unique(m)), modularity = sprintf("%.17g", igraph::modularity(z)))
    }
    table_out(do.call(rbind, all_members), file.path(name, "membership.tsv"))
    table_out(do.call(rbind, all_summaries), file.path(name, "summary.tsv"))
}
# Zachary's karate-club graph is one of the original igraph named graphs.
g <- igraph::make_graph("Zachary")
v <- data.frame(name = as.character(seq_len(igraph::vcount(g))))
e <- as.data.frame(igraph::as_edgelist(g, names = FALSE))
names(e) <- c("from","to")
compare_case("karate", e, v, "auto", 2026L, c(0.5,1,2))
v <- data.frame(name = c("d","c","b","a","x","iso"), type = "control")
e <- data.frame(from = c("a","a","a","b","d","b","b"), to = c("b","b","a","c","c","d","x"),
                weight = c(2,2,1,0.25,4,1.5,0.5), jaccard = c(0.5,0.4,1,0.25,0.01,0.75,0.12))
for (w in c("auto","none","jaccard")) compare_case(paste0("weighted_", w), e, v, w, 61L, c(1,0.5,1))
compare_case("isolates", e[FALSE,], v, "none", 7L, 1)
# Preserve the diagnostic message from upstream for the negative-weight case.
dir.create("negative")
e$weight[1] <- -0.5
table_out(e, "negative/edges.tsv")
table_out(v, "negative/vertices.tsv")
g <- igraph::graph_from_data_frame(e, directed = FALSE, vertices = v)
err <- tryCatch({igraph::cluster_louvain(g); NA_character_}, error = conditionMessage)
stopifnot(!is.na(err))
writeLines(err, "negative/original-error.txt")
