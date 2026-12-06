# Original R 2.1.0 geometry oracle. Only aggregate comparisons leave the validation directory.
suppressPackageStartupMessages({library(ggraph); library(igraph)})
stopifnot(as.character(packageVersion("ggraph")) == "2.1.0",
          as.character(packageVersion("igraph")) == "2.0.3")
out <- commandArgs(trailingOnly=TRUE)[1]
dir.create(out, recursive=TRUE, showWarnings=FALSE)
options(digits=17)
write_tsv <- function(x,f) write.table(as.data.frame(x), f, sep="\t", quote=FALSE, row.names=FALSE, na="NA")
exercise <- function(id,nodes,edges,algorithm,geom,n=100L,seed=47L,iterations=500L,
                     strength=1,fold=FALSE,weighted=FALSE,coordinates=FALSE) {
  dest <- file.path(out,id); dir.create(dest, showWarnings=FALSE)
  write_tsv(nodes,file.path(dest,"vertices.tsv")); write_tsv(edges,file.path(dest,"edges.tsv"))
  graph <- graph_from_data_frame(edges, directed=TRUE, vertices=nodes)
  set.seed(seed)
  layout <- if (coordinates) create_layout(graph, layout="manual", x=x, y=y) else if (algorithm=="linear") {
    create_layout(graph, layout="linear")
  } else if (weighted) create_layout(graph, layout="igraph", algorithm="fr", niter=iterations, weights=attraction) else {
    create_layout(graph, layout="igraph", algorithm="fr", niter=iterations, weights=NA_real_)
  }
  write_tsv(layout[,c("name","x","y")],file.path(dest,"original-nodes.tsv"))
  short <- get_edges("short")(layout)
  write_tsv(short[,c("edge.id","from","to","node1.name","node2.name","x","y","xend","yend","w")],file.path(dest,"original-edges.tsv"))
  p <- ggraph(layout)
  if (geom=="arc") {
    p <- p + geom_edge_arc(aes(width=w,label=edge.id), strength=strength,fold=fold,n=n)
    nonloop <- subset(short, x != xend | y != yend)
    target <- nonloop; target$x <- target$xend; target$y <- target$yend
    controls <- ggraph:::create_arc(nonloop, target, list(strength=strength,fold=fold))
    controls$control <- rep(1:4,nrow(nonloop))
    write_tsv(controls[,c("edge.id","control","x","y")],file.path(dest,"original-controls.tsv"))
  } else if (geom=="link") {
    p <- p + geom_edge_link(aes(width=w,label=edge.id),n=n)
  } else {
    p <- p + geom_edge_link0(aes(width=w))
  }
  layer <- ggplot_build(p+scale_edge_width(range=c(.5,1.5)))$data[[1]]
  if (geom=="link0") {
    original <- data.frame(edge.id=rep(short$edge.id,each=2),point=rep(1:2,nrow(short)),
                           index=rep(0:1,nrow(short)),x=c(rbind(layer$x,layer$xend)),
                           y=c(rbind(layer$y,layer$yend)),edge_width=rep(layer$edge_width,each=2))
  } else {
    original <- data.frame(edge.id=as.integer(layer$label),point=rep(seq_len(n),nrow(layer)/n),
                           index=layer$index,x=layer$x,y=layer$y,edge_width=layer$edge_width)
  }
  write_tsv(original,file.path(dest,"original-paths.tsv"))
}
data("highschool",package="ggraph")
relationships <- transform(highschool,from=as.character(from),to=as.character(to),w=year)
students <- data.frame(name=unique(c(relationships$from,relationships$to)))
exercise("highschool-arc",students,relationships,"linear","arc")
exercise("highschool-fr",students,relationships,"fr","link")
vertices <- data.frame(name=letters[1:5], x=c(0,0,1,2,3), y=c(-1,-1,2,0,-2))
edges <- data.frame(from=c("a","a","c","d","a","b","d","d"),to=c("b","c","a","c","c","d","b","d"),
                    w=c(50,1,4,NA,Inf,2,-Inf,99),attraction=c(1,2,3,4,1,1,1,1))
exercise("folded-arc",vertices,edges,"manual","arc",n=23L,strength=-.4,fold=TRUE,coordinates=TRUE)
exercise("link0",vertices,edges,"manual","link0",coordinates=TRUE)
exercise("weighted-fr",vertices["name"],edges,"fr","link",n=13L,iterations=17L,weighted=TRUE)
