# Synthetic reference using explicit integer edge endpoints and independent vertex attributes.
file <- commandArgs(trailingOnly=TRUE)
stopifnot(length(file)==1L)
g <- igraph::make_empty_graph(n=4,directed=TRUE)
g <- igraph::set_vertex_attr(g,"name",value=c("001","A","B","NA"))
g <- igraph::set_vertex_attr(g,"logFC",value=c(-0.2,NA_real_,0.5,NA_real_))
g <- igraph::set_vertex_attr(g,"padj",value=c(1e-12,NA_real_,0.75,NA_real_))
g <- igraph::set_vertex_attr(g,"group",value=c("target","source","both","isolated"))
g <- igraph::add_edges(g,c(2,1,2,3,2,3,3,2,3,3))
g <- igraph::set_edge_attr(g,"importance",value=c(0.1,0.6,0.2,0.6,0.2))
g <- igraph::set_edge_attr(g,"tag",value=c("NA","007","label with space","reverse","loop"))
ref <- tidygraph::as_tbl_graph(g)
observed <- readRDS(file)
stopifnot(inherits(observed,"tbl_graph"),igraph::is_directed(observed),
          igraph::vcount(observed)==4L,igraph::ecount(observed)==5L,
          identical(tidygraph::as_tibble(ref),tidygraph::as_tibble(observed)),
          identical(tidygraph::as_tibble(ref,active="edges"),
                    tidygraph::as_tibble(observed,active="edges")))
cat("Graph identity and both attributed tables passed\n")
