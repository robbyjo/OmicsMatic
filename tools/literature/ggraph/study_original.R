# Independently construct the plotting layers in the published R scripts.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(4L,5L))
directory <- args[1]; style <- args[2]; output <- args[3]; seed <- as.integer(args[4])
stopifnot(dir.create(output, recursive = TRUE), style %in% c("p032-fig3", "p032-fig4", "p100-fig4d"))
suppressPackageStartupMessages(library(ggraph))
suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(ggplot2))
stopifnot(as.character(packageVersion("ggraph"))=="2.1.0",as.character(packageVersion("igraph"))=="2.0.3")
read_input <- function(name) read.delim(file.path(directory,name), check.names=FALSE,stringsAsFactors=FALSE,
                                        quote="",comment.char="",na.strings=c("NA","\\N"))
n <- read_input("nodes.tsv")
e <- read_input("edges.tsv")
save_table <- function(df, fn) {
  old <- options(digits=17)
  on.exit(options(old))
  write.table(df,file.path(output,fn),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
if (style=="p100-fig4d") {
  # Reconstruct node aesthetics from the original expression results, separately
  # from the Python preparer. The dark green threshold in the notebook is +0.1.
  raw <- read_input("source-nodes.tsv")
  regulator <- raw$is_source == "true"
  fill <- ifelse(regulator,"darkred","grey80")
  fill[which(!regulator & raw$pvals_adj<=0.01 & raw$logfoldchanges>0.1)] <- "steelblue1"
  fill[which(!regulator & raw$pvals_adj<=0.01 & raw$logfoldchanges<0.1)] <- "darkgreen"
  selected <- which(!regulator & fill %in% c("steelblue1","darkgreen"))
  sz <- ifelse(regulator,6,1.5)
  sz[selected] <- scales::rescale(abs(raw$logfoldchanges[selected]),to=c(2,4.5))
  labels <- ifelse(regulator | raw$pvals_adj<=.01 & abs(raw$logfoldchanges)>=.6,raw$name,"")
  n <- data.frame(name=raw$name,fill=fill,size=sz,label=labels,font=ifelse(regulator,2,4),
                  label_size=ifelse(regulator,1,.6),stringsAsFactors=FALSE)
  save_table(n,"source-styles.tsv")
  if (length(args)==5L) {
    stopifnot(args[5]=="omit-text")
    n$label <- ""
  }
}
names(e)[names(e)=="weight"] <- if (style=="p100-fig4d") "importance" else "padj"
names(e)[names(e)=="colour_value"] <- "log2FoldChange"
names(e)[names(e)=="linetype"] <- "assay"
if (style=="p032-fig3") names(n)[names(n)=="fill"] <- "regulation_direction"
g <- igraph::graph_from_data_frame(e, directed=TRUE, vertices=n)
set.seed(seed)
if (style=="p100-fig4d") {
  ng <- tidygraph::as_tbl_graph(g)
  pos <- create_layout(ng,layout="igraph",algorithm="fr")
  p <- ggraph(ng,layout=pos)+
    geom_edge_link(aes(edge_width=importance),edge_colour="grey90")+
    geom_node_point(aes(fill=I(fill),size=I(size)),shape=21,colour="black")+
    theme_graph(foreground="white",fg_text_colour="white")+
    geom_node_text(aes(label=label,size=label_size,fontface=I(font)),repel=TRUE,family="Helvetica")+
    theme_void()+scale_edge_width(range=c(.2,1))+scale_size(range=c(3,5))+theme(legend.position="none")
} else {
  pos <- create_layout(g, layout="linear", circular=FALSE)
  p <- ggraph(g,layout=pos)
  if (style=="p032-fig3") {
    p <- p+geom_edge_arc(aes(colour=log2FoldChange,edge_width=padj),
      arrow=grid::arrow(angle=30,length=grid::unit(3,"mm"),type="open"),
      start_cap=circle(6,"mm"),end_cap=circle(6,"mm"))+
      scale_edge_color_gradient2(mid="white",high="#994455",low="#004488",midpoint=0,na.value="white",limits=c(-3,1.5))+
      geom_node_point(aes(fill=regulation_direction),shape=21,size=11,alpha=.6,stroke=1,color="grey70")+
      scale_fill_manual(values=c("Rest maintenance factor"="#DDDDDD","Activation promoter"="white","Not Perturbed"="white","NS"="grey70"))+
      scale_edge_width(range=c(.5,1.5))
  } else {
    p <- p+geom_edge_arc(aes(colour=log2FoldChange,linetype=assay,edge_width=padj),
      arrow=grid::arrow(angle=30,length=grid::unit(4,"mm"),type="open"),
      start_cap=circle(5,"mm"),end_cap=circle(5,"mm"))+
      scale_edge_color_gradient2(mid="white",high="#994455",low="#004488",midpoint=0,na.value="white",limits=c(-2.5,2.25))+
      geom_node_point(shape=21,size=11,fill="#DDDDDD",color="grey70")+
      scale_edge_width(range=c(.7,1.7))+labs(edge_width="-log10(padj)")
  }
  p <- p+geom_node_text(aes(label=name),nudge_y=0,size=3)+theme_graph(base_family="sans",base_size=11)
}
b <- ggplot_build(p)
save_table(data.frame(name=pos$name,x=pos$x,y=pos$y,circular=pos$circular),"layout.tsv")
b1 <- b$data[[1]]
# ggraph::StatEdgeLink renumbers groups after dropping coincident endpoints.
# Confirm the returned groups can be mapped to the surviving ordered edges.
active <- which(!(pos$x[match(e$from,pos$name)]==pos$x[match(e$to,pos$name)] &
                   pos$y[match(e$from,pos$name)]==pos$y[match(e$to,pos$name)]))
gr <- unique(b1$group)
stopifnot(length(active)==length(gr))
id <- active[match(b1$group,gr)]
save_table(data.frame(edge_id=id,from=e$from[id],to=e$to[id],b1[,c("group","index","x","y","edge_width","edge_colour","edge_linetype","edge_alpha")]),"edge-paths.tsv")
for (i in c(2,3)) {
  cols <- if(i==2)c("x","y","fill","colour","size","shape","alpha","stroke") else
    c("x","y","label","size","fontface","family","angle","alpha")
  df <- b$data[[i]]
  stopifnot(nrow(df)==nrow(pos))
  save_table(data.frame(name=pos$name,df[,intersect(cols,names(df)),drop=FALSE]),
             if(i==2)"node-points.tsv" else "node-labels.tsv")
}
ggsave(file.path(output,"graph.png"),p,width=10,height=10,units="in",dpi=150)
