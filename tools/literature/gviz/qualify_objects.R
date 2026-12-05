# Compare independently constructed original S4 tracks with those returned by the normal CLI.
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(Gviz))
if (requireNamespace("GenomicInteractions",quietly=TRUE)) loadNamespace("GenomicInteractions")
left <- readRDS(a[1]);right <- readRDS(a[2])
stopifnot(length(left)==length(right))
n <- 0L; coordinate_count <- 0L; data_values <- 0L; gene_rows <- 0L; arcs <- list()
as_table <- function(file) read.delim(file.path(a[4],file),colClasses="character",check.names=FALSE)
as_keys <- function(d) sort(do.call(paste,c(d,sep="|")))
walk <- function(x,y) {
  stopifnot(identical(class(x),class(y)),identical(slot(x,"name"),slot(y,"name")))
  n <<- n+1L
  if (is(x,"HighlightTrack")) {
    xa <- slot(x,"trackList");ya <- slot(y,"trackList")
    stopifnot(length(xa)==length(ya))
    for(i in seq_along(xa)) walk(xa[[i]],ya[[i]])
  }
  if ("range" %in% slotNames(x)) {
    xx <- slot(x,"range");yy <- slot(y,"range")
    stopifnot(identical(as.integer(start(xx)),as.integer(start(yy))),
              identical(as.integer(end(xx)),as.integer(end(yy))))
    if (is(xx,"GenomicRanges")) {
       stopifnot(identical(as.character(seqnames(xx)),as.character(seqnames(yy))),
                 identical(as.character(strand(xx)),as.character(strand(yy))))
    }
    coordinate_count <<- coordinate_count+length(xx)
  }
  if ("data" %in% slotNames(x) && is.matrix(slot(x,"data"))) {
    dx <- slot(x,"data");dy <- slot(y,"data")
    stopifnot(identical(dim(dx),dim(dy)),identical(as.numeric(dx),as.numeric(dy)))
    data_values <<- data_values+length(dx)
  }
  if (is(x,"GeneRegionTrack") && a[5] %in% c("source-fusion-style","tabular")) {
    d <- as_table(if (a[5]=="source-fusion-style") "chr12-gene.tsv" else "generic-gene.tsv")
    view <- function(t) {rr <- ranges(t); data.frame(chrom=as.character(seqnames(rr)),start=start(rr),end=end(rr),
                    strand=as.character(strand(rr)),gene=gene(t),transcript=transcript(t),exon=exon(t),
                    symbol=symbol(t),feature=feature(t),stringsAsFactors=FALSE)}
    stopifnot(identical(as_keys(view(x)),as_keys(d)),identical(as_keys(view(y)),as_keys(d)))
    gene_rows <<- gene_rows+nrow(d)
  }
  if (is(x,"InteractionTrack")) {
    scored <- slot(x,"name")=="P153 links"
    d <- as_table(if(scored) "stranded-links.tsv" else "links.tsv");s <- as.numeric(d$score)
    if (scored) {i <- order(s);s <- s[i];d <- d[i,]}
    anchors_checked <- function(t) {
      gi <- slot(t,"giobject")
      for (k in c("first","second")) {
        endpoints <- InteractionSet::anchors(gi,type=k)
        suffix <- if (k=="first") "" else "2"
        stopifnot(identical(as.character(seqnames(endpoints)),d[[paste0("chrom",suffix)]]),
                  identical(start(endpoints),as.integer(d[[paste0("start",suffix)]])),
                  identical(end(endpoints),as.integer(d[[paste0("end",suffix)]])))
        if(scored) stopifnot(identical(as.character(strand(endpoints)),d[[paste0("strand",suffix)]]))
      }
      if(!scored) {
        stopifnot(all(GenomicInteractions::interactionCounts(gi)==1))
        return(list(ordered_anchor_pairs=nrow(d),unit_counts=TRUE))
      }
      target <- .177
      fdr <- 1-2*pmax(0,(log10(s)-log10(target))/(1-log10(target)))
      colors <- c("#E9D3EA","#E9D3EA","#805487","#4D1757")
      stopifnot(identical(as.numeric(gi$anchor1.score),s),isTRUE(all.equal(gi$fdr,fdr,tolerance=1e-15)),
                identical(Gviz::displayPars(t,"interaction.dimension"),"width"),
                identical(Gviz::displayPars(t,"interaction.measure"),"fdr"))
      for (param in c("col.interactions","col.anchors.fill","col.anchors.line"))
          stopifnot(identical(unname(Gviz::displayPars(t,param)),colors))
      list(ordered_anchor_pairs=nrow(d),strands_match=TRUE,scores=s,fdr=as.numeric(gi$fdr),line_width=1-as.numeric(gi$fdr),
           all_three_color_vectors=colors)
    }
    xx <- anchors_checked(x);yy <- anchors_checked(y);stopifnot(identical(xx,yy))
    arcs[[slot(x,"name")]] <<- xx
  }
}
for (i in seq_along(left)) walk(left[[i]],right[[i]])
writeLines(jsonlite::toJSON(list(objects=n,coordinate_ranges=coordinate_count,matrix_values=data_values,
  input_gene_rows_exact=gene_rows,interactions=arcs),auto_unbox=TRUE,digits=NA),a[3])
