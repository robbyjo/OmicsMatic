# Reproduce the rectangular annotation on a public group summary or HPRC subset.
# Arguments: prepared input directory, new direct output directory, heatmap offset.
suppressPackageStartupMessages(library(ggtree))
suppressPackageStartupMessages(library(ggplot2))
stopifnot(as.character(packageVersion("ggtree"))=="3.2.1")
args <- commandArgs(TRUE)
src <- args[1]; out <- args[2]; off <- as.numeric(args[3])
options(digits=17)
tr <- ape::read.tree(file.path(src,"tree.nwk"))
md <- read.delim(file.path(src,"metadata.tsv"),check.names=FALSE,stringsAsFactors=FALSE)
hm <- read.delim(file.path(src,"heatmap.tsv"),row.names=1,check.names=FALSE)
p <- ggtree(tr,layout="rectangular",ladderize=as.logical(args[4]),right=FALSE) %<+% md
p <- p + geom_tippoint(aes(colour=group)) + geom_tiplab(aes(label=display,colour=group))
p <- gheatmap(p,hm,offset=off,width=0.65)
write_tsv <- function(dat,name) write.table(dat,file.path(out,name),sep="\t",row.names=FALSE,quote=FALSE,na="NA")
write_tsv(p$data,"nodes.tsv")
b <- ggplot_build(p)$data
for (i in 1:2) write_tsv(b[[i]][,c("node","parent","x","y","xend","yend")],paste0("segments-",i,".tsv"))
ix <- which(vapply(p$layers,function(layer) inherits(layer$geom,"GeomTile"),logical(1)))
tiles <- p$layers[[ix]]$data
tiles$fill <- b[[ix]]$fill
write_tsv(tiles,"heatmap.tsv")
ggsave(file.path(out,"tree.pdf"),plot=p,width=10,height=8,units="in",useDingbats=FALSE)
