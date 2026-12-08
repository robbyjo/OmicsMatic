# Graph identities are process-specific; compare the complete original scientific topology and attributes.
a <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(numbat))
paths <- sort(list.files(a[1],pattern="\\.rds$"))
stopifnot(identical(paths,sort(list.files(a[2],pattern="\\.rds$"))))
graphs <- other <- vertices <- edges <- 0L
for (name in paths) {
    x <- readRDS(file.path(a[1],name))
    y <- readRDS(file.path(a[2],name))
    stopifnot(identical(class(x),class(y)))
    if (inherits(x,"igraph")) {
        for (extract in list(igraph::as_edgelist,igraph::vertex_attr,igraph::edge_attr,igraph::graph_attr)) {
            stopifnot(isTRUE(all.equal(extract(x),extract(y),tolerance=0)))
        }
        stopifnot(identical(igraph::is_directed(x),igraph::is_directed(y)))
        graphs <- graphs+1L; vertices <- vertices+igraph::vcount(x); edges <- edges+igraph::ecount(x)
    } else {
        stopifnot(isTRUE(all.equal(x,y,tolerance=0)))
        other <- other+1L
    }
}
write.table(data.frame(graphs=graphs,other_rds=other,vertices=vertices,edges=edges),
    a[3],sep="\t",quote=FALSE,row.names=FALSE)
