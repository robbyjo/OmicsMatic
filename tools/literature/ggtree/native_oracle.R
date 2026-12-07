# Run only with the locked original ggtree 3.2.1. The inputs are mammalian reference gene trees.
suppressPackageStartupMessages(library(ggtree))
suppressPackageStartupMessages(library(ggplot2))
stopifnot(as.character(packageVersion("ggtree"))=="3.2.1")
args <- commandArgs(TRUE)
src <- args[1]; out <- args[2]; ladder <- as.logical(args[3]); right <- as.logical(args[4])
lengths <- args[5]; shift <- as.numeric(args[6]); offset <- as.numeric(args[7]); width <- as.numeric(args[8])
options(digits=17)
tree <- ape::read.tree(file.path(src,"tree.nwk"))
metadata <- read.delim(file.path(src,"metadata.tsv"),check.names=FALSE,stringsAsFactors=FALSE,quote="")
matrix <- read.delim(file.path(src,"heatmap.tsv"),check.names=FALSE,stringsAsFactors=FALSE,row.names=1,quote="")
p <- ggtree(tree,ladderize=ladder,right=right,branch.length=lengths,root.position=shift) %<+% metadata
p <- p + geom_tippoint(aes(colour=event)) + geom_tiplab(aes(label=species,colour=event))
plot <- gheatmap(p,matrix,offset=offset,width=width)
built <- ggplot_build(plot)
write.table(p$data,file.path(out,"nodes.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
for (i in 1:2) {
    z <- built$data[[i]][,c("node","parent","x","y","xend","yend")]
    write.table(z,file.path(out,paste0("segments-",i,".tsv")),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
}
points <- built$data[[3]]
write.table(points[,c("node","x","y","colour")],file.path(out,"points.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
# Original gheatmap stores its complete value-to-tip matching in layer data; ggplot adds mapped fills and tile bounds.
i <- which(vapply(plot$layers,function(layer) inherits(layer$geom,"GeomTile"),logical(1)))
v <- plot$layers[[i]]$data[,c("lab","variable","value","x","y","width")]
tile <- built$data[[i]]
stopifnot(nrow(v)==nrow(tile))
v$fill <- tile$fill
v$height <- tile$ymax-tile$ymin
write.table(v,file.path(out,"heatmap.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
ggsave(file.path(out,"source.pdf"),plot,width=12,height=max(5,ape::Ntip(tree)*.2),units="in",limitsize=FALSE)
