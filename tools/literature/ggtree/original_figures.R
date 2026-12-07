# Literal original ggtree 3.2.1 calls on the published geiger phylogenies.
# Rscript --vanilla original_figures.R prepare EXTRACTED_REFERENCE_DIR INPUTS
# Rscript --vanilla original_figures.R CASE INPUTS OUTPUT_DIR
args <- commandArgs(TRUE);stopifnot(length(args)==3L)
options(digits=17)
name <- args[1];inputs <- args[2];out <- args[3];dir.create(out,recursive=TRUE,showWarnings=FALSE)
w <- function(x,f) write.table(as.data.frame(x), file.path(out,f), sep="\t", quote=FALSE,row.names=FALSE,na="NA")
if(name=="prepare") {
    load(file.path(inputs,"geospiza.rda"));load(file.path(inputs,"primates.rda"))
    stopifnot(length(primates$phy$tip.label)==233L,length(primates$dat)==233L,
              length(geospiza$phy$tip.label)==14L, identical(dim(geospiza$dat),c(13L,5L)))
    ape::write.tree(primates$phy,file.path(out,"primates.nwk"),digits=15)
    ape::write.nexus(primates$phy,file=file.path(out,"primates.nex"))
    ape::write.tree(geospiza$phy,file.path(out,"finches.nwk"),digits=15)
    # Preserve the original taxonomic labels and body-size values.
    taxa <- names(primates$dat)
    w(data.frame(label=rev(taxa),genus=sub("_.*","",rev(taxa)),species=rev(taxa),
                 log_body_size=unname(rev(primates$dat))),"primate-metadata.tsv")
    w(data.frame(label=rownames(geospiza$dat),geospiza$dat,check.names=FALSE),"finch-traits.tsv")
    w(data.frame(node=1:length(geospiza$phy$tip.label),original_name=geospiza$phy$tip.label),"finch-nodes.tsv")
    quit(status=0)
}
suppressPackageStartupMessages(library(ggtree));suppressPackageStartupMessages(library(ggplot2))
stopifnot(as.character(packageVersion("ggtree"))=="3.2.1")
meta <- function(f) read.delim(file.path(inputs,f), check.names=FALSE, quote="", stringsAsFactors=FALSE)
fmt <- "png"
if(name=="primate_default") {
    p <- ggtree(ape::read.tree(file.path(inputs,"primates.nwk")))
} else if(name=="primate_groups") {
    p <- ggtree(ape::read.tree(file.path(inputs,"primates.nwk"))) %<+% meta("primate-metadata.tsv")
    p <- p+geom_tippoint(aes(colour=genus))+geom_tiplab(aes(label=species,colour=genus))
} else if(name=="primate_continuous") {
    p <- ggtree(ape::read.nexus(file.path(inputs,"primates.nex")),layout="circular",right=TRUE)
    p <- p %<+% meta("primate-metadata.tsv")
    p <- p+geom_tippoint(aes(colour=log_body_size))
    fmt <- "pdf"
} else if(name=="finch_heatmap") {
    tr <- ape::read.tree(file.path(inputs,"finches.nwk"))
    p <- ggtree(tr,root.position=0.12,right=TRUE)
    h <- meta("finch-traits.tsv")
    rownames(h) <- h$label;h$label <- NULL
    p <- gheatmap(p,h,width=0.6,offset=0.1)
} else if(name=="finch_fan") {
    tr <- ape::read.tree(file.path(inputs,"finches.nwk"))
    p <- ggtree(tr,layout="fan",open.angle=40,ladderize=FALSE,branch.length="none")
    p <- p %<+% meta("finch-nodes.tsv")
    p <- p+geom_tiplab(aes(label=original_name))
    fmt <- "svg"
} else if(name=="finch_slanted") {
    tr <- ape::read.tree(file.path(inputs,"finches.nwk"))
    p <- ggtree(tr,layout="slanted")+geom_tiplab()
} else if(name=="beast") {
    tr <- treeio::read.beast(file.path(inputs,"annotated.tree"))
    p <- ggtree(tr)+geom_tiplab()
} else stop("Unknown case")
export <- function(d,f) {
    d <- as.data.frame(d)
    for(k in names(d)) if(is.list(d[[k]]))
        d[[k]] <- vapply(d[[k]], function(a) as.character(jsonlite::toJSON(a,auto_unbox=TRUE,digits=NA,na="null")),character(1))
    w(d, f)
}
export(p$data,"nodes.tsv")
plots <- ggplot_build(p)$data
tables <- lapply(seq_along(plots),function(i) {
    table <- plots[[i]]; table$layer <- rep(i,nrow(table));table$geom <- rep(class(p$layers[[i]]$geom)[1],nrow(table));table
})
export(dplyr::bind_rows(tables),"tree-layers.tsv")
if(name=="finch_heatmap") {
    j <- which(vapply(p$layers,function(layer) inherits(layer$geom,"GeomTile"),logical(1)))
    export(p$layers[[j]]$data,"heatmap.tsv")
}
fig <- file.path(out,paste0("tree.",fmt))
switch(fmt, png=png(fig,width=10,height=8,units="in",res=150,type="cairo"),
       pdf=pdf(fig,width=10,height=8,useDingbats=FALSE),svg=svglite::svglite(fig,width=10,height=8))
print(p);dev.off()
