# Independent literal-layer reference on ggraph's complete published highschool network.
# Rscript --vanilla original_figures.R INPUT_DIR STYLE LAYOUT FORMAT SEED OUT_DIR
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==6)
input <- args[1]; style <- args[2]; layout_name <- args[3]
format <- args[4]; seed <- as.integer(args[5]); out <- args[6]
options(digits=17)
library(ggraph)
library(igraph)
library(tidygraph)
stopifnot(as.character(packageVersion("ggraph"))=="2.1.0")
write_tsv <- function(x,path) write.table(x,path,quote=FALSE,sep="\t",row.names=FALSE,na="NA")
if (!dir.exists(input)) {
  dir.create(input,recursive=TRUE)
  data(highschool,package="ggraph")
  all_ids <- sort(unique(c(highschool$from,highschool$to)))
  inbound <- function(year) tabulate(match(highschool$to[highschool$year==year],all_ids),length(all_ids))
  first <- inbound(1957); second <- inbound(1958)
  categories <- c("NS","Rest maintenance factor","Activation promoter","Not Perturbed")
  nodes <- data.frame(name=paste0("V",all_ids),regulation_direction=categories[1+all_ids%%4],
            color=ifelse(second>=first,"steelblue1","darkgreen"),size=2+second/8,
            label=ifelse(seq_along(all_ids)<=12,paste0("V",all_ids),""),font=ifelse(second>=first,2,4),
            label.cex=ifelse(second>=first,1,.6))
  to <- match(highschool$to,all_ids)
  edges <- data.frame(from=paste0("V",highschool$from),to=paste0("V",highschool$to),
            importance=first[to]+second[to],padj=1+abs(second[to]-first[to]),
            log2FoldChange=log2((second[to]+1)/(first[to]+1)),assay=paste0("Year",highschool$year))
  angle <- seq(0,2*pi,length.out=nrow(nodes)+1)[-1]
  write_tsv(nodes,file.path(input,"nodes.tsv"));write_tsv(edges,file.path(input,"edges.tsv"))
  write_tsv(nodes["name"],file.path(input,"basic-nodes.tsv"))
  write_tsv(edges[c("from","to")],file.path(input,"basic-edges.tsv"))
  write_tsv(data.frame(name=rev(nodes$name),x=rev(cos(angle)),y=rev(sin(angle))),file.path(input,"coords.tsv"))
}
basic <- style %in% c("link","arc")
file_prefix <- if (basic) "basic-" else ""
nodes <- read.delim(file.path(input,paste0(file_prefix,"nodes.tsv")),check.names=FALSE,stringsAsFactors=FALSE)
edges <- read.delim(file.path(input,paste0(file_prefix,"edges.tsv")),check.names=FALSE,stringsAsFactors=FALSE)
coords <- read.delim(file.path(input,"coords.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
stopifnot(all(c("from","to")==names(edges)[1:2]))
graph <- graph_from_data_frame(edges,directed=TRUE,vertices=nodes)
ng <- as_tbl_graph(graph)
set.seed(seed)
xy <- if(layout_name=="linear") create_layout(ng,layout="linear",circular=FALSE) else
      if(layout_name=="fr") create_layout(ng,layout="igraph",algorithm="fr") else
      create_layout(ng,layout="manual",x=coords$x[match(nodes$name,coords$name)],y=coords$y[match(nodes$name,coords$name)])
if (basic) {
  p <- ggraph(ng,layout=xy)
  if (style == "arc") p <- p + geom_edge_arc() else p <- p + geom_edge_link()
  p <- p + geom_node_point() + geom_node_text(aes(label=name))
} else if (style=="p100-fig4d") {
  p <- ggraph(ng,layout=xy) +
    geom_edge_link(aes(edge_width=importance),edge_colour="grey90") +
    geom_node_point(aes(fill=I(color),size=I(size)),shape=21,colour="black") +
    theme_graph(foreground="white",fg_text_colour="white") +
    geom_node_text(aes(label=label,size=label.cex,fontface=I(font)),repel=TRUE,family="Helvetica") +
    theme_void() + scale_edge_width(range=c(.2,1)) + scale_size(range=c(3,5)) +
    theme(legend.position="none")
} else if (style=="p032-fig3") {
  p <- ggraph(graph,layout=xy) +
    geom_edge_arc(aes(color=log2FoldChange,edge_width=padj),
      arrow=grid::arrow(angle=30,length=grid::unit(3,"mm"),type="open"),
      start_cap=circle(6,"mm"),end_cap=circle(6,"mm")) +
    scale_edge_color_gradient2(mid="white",high="#994455",low="#004488",midpoint=0,na.value="white",limits=c(-3,1.5)) +
    geom_node_point(shape=21,size=11,aes(fill=regulation_direction),alpha=.6,stroke=1,color="grey70") +
    scale_fill_manual(values=c("Rest maintenance factor"="#DDDDDD","Activation promoter"="white","Not Perturbed"="white","NS"="grey70")) +
    scale_edge_width(range=c(.5,1.5)) + geom_node_text(aes(label=name),nudge_y=0,size=3) +
    theme_graph(base_family="sans",base_size=11)
} else if (style=="p032-fig4") {
  p <- ggraph(graph,layout=xy) +
    geom_edge_arc(aes(color=log2FoldChange,linetype=assay,edge_width=padj),
      arrow=grid::arrow(angle=30,length=grid::unit(4,"mm"),type="open"),
      start_cap=circle(5,"mm"),end_cap=circle(5,"mm")) +
    scale_edge_color_gradient2(mid="white",high="#994455",low="#004488",midpoint=0,na.value="white",limits=c(-2.5,2.25)) +
    geom_node_point(shape=21,size=11,fill="#DDDDDD",color="grey70") +
    scale_edge_width(range=c(.7,1.7)) + geom_node_text(aes(label=name),nudge_y=0,size=3) +
    labs(edge_width="-log10(padj)") + theme_graph(base_family="sans")
} else stop("Unknown style")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
edge <- get_edges("short")(xy)
layers <- ggplot_build(p)$data
paths <- layers[[1]]
idx <- match(as.character(paths$group),as.character(edge$edge.id))
stopifnot(!anyNA(idx),all(xy$name[edge$from]==edges$from),all(xy$name[edge$to]==edges$to))
sel <- function(t, fields) t[,intersect(fields,names(t)),drop=FALSE]
write_tsv(data.frame(name=xy$name,x=xy$x,y=xy$y,circular=xy$circular),file.path(out,"layout.tsv"))
write_tsv(cbind(edge_id=edge$edge.id[idx],from=edges$from[idx],to=edges$to[idx],sel(paths,c("group","index","x","y","edge_width","edge_colour","edge_linetype","edge_alpha"))),file.path(out,"edge-paths.tsv"))
write_tsv(cbind(name=xy$name,sel(layers[[2]],c("x","y","fill","colour","size","shape","alpha","stroke"))),file.path(out,"node-points.tsv"))
write_tsv(cbind(name=xy$name,sel(layers[[3]],c("x","y","label","size","fontface","family","angle","alpha"))),file.path(out,"node-labels.tsv"))
ggsave(file.path(out,paste0("graph.",format)),p,width=8,height=8,units="in",dpi=96)
