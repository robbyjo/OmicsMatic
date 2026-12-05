# Direct original and packaged comparison for missing versus literal exon and symbol identifiers.
a <- commandArgs(TRUE)
suppressPackageStartupMessages(library(Gviz))
options(ucscChromosomeNames=FALSE)
d <- data.frame(chrom="chr7",start=c(100L,145L,210L,250L),end=c(120L,170L,230L,270L),strand="+",
                gene=c("g1","g1","g2","g3"),transcript=c("tx1","tx1","tx2","tx3"),
                exon=c(NA_character_,"NA","e3","e4"),symbol=c("NA","NA",NA_character_,"GENE3"),
                feature="protein_coding",stringsAsFactors=FALSE)
key <- function(t) {
  r <- ranges(t)
  list(start=as.integer(start(r)),end=as.integer(end(r)),exon=as.character(exon(t)),
       id=as.character(S4Vectors::mcols(r)$id),symbol=as.character(symbol(t)))
}
expected <- list(start=d$start,end=d$end,exon=d$exon,id=d$exon,symbol=d$symbol)
if (a[1]=="original") {
  write.table(d,file.path(a[2],"missing.tsv"),sep="\t",row.names=FALSE,quote=FALSE,na="")
  track <- GeneRegionTrack(rstarts=d$start,rends=d$end,strand=d$strand,gene=d$gene,transcript=d$transcript,
     exon=d$exon,symbol=d$symbol,feature=d$feature,genome="hg19",chromosome="chr7",name="Genes",
     transcriptAnnotation="symbol",showId=FALSE,collapseTranscripts=FALSE)
  stopifnot(identical(key(track),expected))
  png(file.path(a[2],"direct.png"),width=10,height=7,units="in",res=120,type="cairo")
  drawn <- plotTracks(list(track),chromosome="chr7",from=90L,to=280L)
  dev.off()
  stopifnot(nrow(drawn[[1]]@imageMap@coords)>0)
} else {
  tr <- readRDS(file.path(a[2],"run","results","track-objects.rds"))
  stopifnot(length(tr)==1L,identical(key(tr[[1]]),expected))
}
