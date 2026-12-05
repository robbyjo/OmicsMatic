# Independent calls to the original releases on the declared calibration inputs.
a <- commandArgs(TRUE)
case <- a[1]; version <- a[2]; fmt <- a[3]; folder <- a[4]; out <- a[5]
suppressPackageStartupMessages(library(Gviz))
stopifnot(as.character(packageVersion("Gviz"))==version)
options(ucscChromosomeNames=FALSE)
read_input <- function(n) read.delim(file.path(folder,n),colClasses="character",check.names=FALSE,
                                      quote="",na.strings=character(),stringsAsFactors=FALSE)
ext <- function(file) system.file("extdata",file,package="Gviz",mustWork=TRUE)
gene_track <- function(d, chrom, assembly, name, fusion=FALSE) {
 args <- list(rstarts=as.integer(d$start),rends=as.integer(d$end),strand=d$strand,
              gene=d$gene,transcript=d$transcript,exon=d$exon,symbol=d$symbol,feature=d$feature,
              genome=assembly,chromosome=chrom,name=name)
 settings <- if (fusion) list(stacking="squish",showId=TRUE,geneSymbol=TRUE,rotation.title=90,
                              col.title="#3A3A3A",fill="#7D7D7D",col="#7D7D7D") else
                              list(transcriptAnnotation="symbol",showId=FALSE,collapseTranscripts=FALSE)
 track <- do.call(GeneRegionTrack,c(args,settings))
 stopifnot(length(ranges(track))==nrow(d))
 track
}
annotation <- function(d, chr, assembly, name) {
 d <- d[d$chrom==chr,,drop=FALSE]
 AnnotationTrack(start=as.integer(d$start),end=as.integer(d$end),strand=d$strand,id=d$id,
                 genome=assembly,chromosome=chr,name=name,showFeatureId=TRUE,featureAnnotation="id")
}
data_track <- function(d, kind, name) {
 v <- t(as.matrix(as.data.frame(lapply(d[-(1:3)],as.numeric),check.names=FALSE)))
 rownames(v) <- names(d)[-(1:3)]
 DataTrack(start=as.integer(d$start),end=as.integer(d$end),data=v,type=kind,genome="hg38",chromosome="chr1",name=name)
}
coords <- function(chr,start,end) GenomicRanges::GRanges(chr,IRanges::IRanges(as.integer(start),as.integer(end)))
arc <- function(scored) {
 d <- read_input(if(scored) "stranded-links.tsv" else "links.tsv");s <- as.numeric(d$score); threshold <- .177
 if(scored) {o <- order(s);s <- s[o];d <- d[o,]}
 r1 <- coords(d$chrom,d$start,d$end);r2 <- coords(d$chrom2,d$start2,d$end2)
 if(!scored) return(GenomicInteractions::InteractionTrack(
       GenomicInteractions::GenomicInteractions(r1,r2,counts=rep(1L,nrow(d))),chromosome="chr1",name="Ordinary links"))
 strand(r1) <- d$strand
 strand(r2) <- d$strand2
 S4Vectors::mcols(r1)$score <- s
 scaled <- pmax(0,(log10(s)-log10(threshold))/(1-log10(threshold)))
 gi <- GenomicInteractions::GenomicInteractions(r1,r2,fdr=1-2*scaled)
 tr <- GenomicInteractions::InteractionTrack(gi,chromosome="chr1",start=100L,end=300L,name="P153 links")
 # Linear channel interpolation between the two endpoint colors in the original figure script.
 palette <- grDevices::colorRamp(c("#e9d3ea","#430b4e"))
 tval <- pmin(1,pmax(0,(s-threshold)/(1-threshold)))
 rgbvals <- palette(tval)
 colors <- grDevices::rgb(rgbvals[,1]/255,rgbvals[,2]/255,rgbvals[,3]/255)
 displayPars(tr) <- list(plot.outside=FALSE,col.interactions=colors,col.anchors.line=colors,col.anchors.fill=colors,
                         interaction.dimension="width",interaction.measure="fdr")
 tr
}
width <- 10; height <- 7; style <- list()
if(case=="human-cpg-bigwig"){
 chr <- "chr7"; lo <- 26548000L;hi <- 26576500L
 b <- rtracklayer::import(rtracklayer::BigWigFile(ext("test.bw")),which=coords(chr,lo,hi))
 tr <- list(GenomeAxisTrack(name="Axis"),annotation(read_input("cpg.tsv"),chr,"hg19","CpG islands"),
            DataTrack(range=b,data=as.numeric(b$score),type="histogram",name="Example signal",chromosome=chr,genome="hg19"))
} else if(case=="human-gtf") {
 chr <- "chr1";lo <- 66999000L;hi <- 67300000L
 tr <- list(GenomeAxisTrack(name="Axis"),GeneRegionTrack(range=ext("test.gtf"),genome="hg19",chromosome=chr,
             name="SGIP1 gene model",transcriptAnnotation="symbol",showId=FALSE,collapseTranscripts=FALSE))
} else if(case=="source-fusion-style"){
 chr <- "chr12";lo <- 2966000L;hi <- 2986000L;width <- 6;height <- 2.5
 gene <- gene_track(read_input("chr12-gene.tsv"),chr,"hg19","Gene",TRUE)
 aln <- AlignmentsTrack(range=ext("gapped.bam"),start=lo,end=hi,genome="hg19",chromosome=chr,name="Alignments",
   isPaired=TRUE,fontfamily="sans",fontfamily.title="sans",rotation.title=90,col.title="#3A3A3A",col.axis="#3A3A3A",
   lwd.coverage=1,fill.coverage="#023471",col.coverage="#023471",col.sashimi="#8E98BD",coverageHeight=10,
   sashimiHeight=10,lwd.sashimiMax=4)
 hi_rows <- read_input("highlight.tsv")
 tr <- list(HighlightTrack(trackList=list(gene,aln),start=as.integer(hi_rows$start),end=as.integer(hi_rows$end),
       chromosome=chr,col="#00C750",fill="#00C750",inBackground=TRUE,lwd=0))
 style <- list(type=c("coverage","sashimi"),collapseTranscripts="meta",transcriptAnnotation="transcript",
   cex.main=2,title.width=1,cex.title=0.8,sizes=c(.2,.8),margin=.5,innerMargin=.3)
} else if(case=="tabular"){
 chr <- "chr1";lo <- 100L;hi <- 300L
 tr <- list(GenomeAxisTrack(name="Axis"),gene_track(read_input("generic-gene.tsv"),chr,"hg38","Genes"),
       annotation(read_input("annotation.tsv"),chr,"hg38","Intervals"),data_track(read_input("signal.tsv"),"histogram","Signal"),
       data_track(read_input("signal.tsv"),"p","CADD-style points"),data_track(read_input("heat.tsv"),"heatmap","Matrix"))
} else if(case=="arcs"){
 chr <- "chr1";lo <- 100L;hi <- 300L
 tr <- list(GenomeAxisTrack(name="Axis"),arc(FALSE),arc(TRUE))
} else stop("Unknown independent control")
path <- file.path(out,paste0("plot.",fmt))
if(fmt=="png") png(path,width=width,height=height,units="in",res=120,type="cairo") else
   pdf(path,width=width,height=height,useDingbats=FALSE)
drawn <- do.call(Gviz::plotTracks,c(list(trackList=tr,chromosome=chr,from=lo,to=hi),style))
grDevices::dev.off()
saveRDS(tr,file.path(out,"direct.rds"))
# Gene box device coordinates come from Gviz's drawn image map, after clipping and layout.
gene_boxes <- vapply(drawn, function(track) {
    if (!is(track,"GeneRegionTrack") || is.null(track@imageMap)) return(0L)
    as.integer(nrow(track@imageMap@coords))
}, integer(1))
writeLines(as.character(sum(gene_boxes)), file.path(out,"gene-box-count.txt"))
