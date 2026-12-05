# Export the original human Gviz vignette intervals and construct the software controls.
args <- commandArgs(TRUE)
work <- args[1]
dir.create(work, recursive = TRUE, showWarnings = FALSE)
suppressPackageStartupMessages(library(Gviz))
write_tsv <- function(d, name) write.table(d, file.path(work, name), sep = "\t",
                                          row.names = FALSE, quote = FALSE, na = "NA")
data(cpgIslands, package = "Gviz")
stopifnot(as.character(unique(seqnames(cpgIslands))) == "chr7", all(genome(cpgIslands)=="hg19"))
write_tsv(data.frame(chrom="chr7",start=start(cpgIslands),end=end(cpgIslands),
                     id=paste0("CpG",seq_along(cpgIslands)),strand=as.character(strand(cpgIslands))), "cpg.tsv")
data(alTrackGenes, package = "Gviz")
d <- ranges(bmt)
stopifnot(chromosome(bmt)=="chr12",genome(bmt)=="hg19",length(d)==126)
write_tsv(data.frame(chrom=as.character(seqnames(d)),start=start(d),end=end(d),strand=as.character(strand(d)),
                     gene=as.character(gene(bmt)), transcript=as.character(transcript(bmt)),exon=as.character(exon(bmt)),
                     symbol=as.character(symbol(bmt)),feature=as.character(feature(bmt))), "chr12-gene.tsv")
# A constructed highlight lies within the public package BAM. It is not a documented fusion breakpoint.
write_tsv(data.frame(chrom="chr12",start=2967900,end=2968200),"highlight.tsv")
write_tsv(data.frame(chrom="chr1",start=c(85,115,190,280),end=c(100,145,210,300),
                     strand=c("+","+","-","-"),gene=c("g1","g1","g2","g2"),
                     transcript=c("txA","txA","txB","txB"),exon=c("e1","e2","e3","e4"),
                     symbol=c("A","A","B","B"),feature="protein_coding"),"generic-gene.tsv")
write_tsv(data.frame(chrom=c("chr1","chr1","chr1","chr2"),start=c(50,100,300,150),end=c(100,100,330,170),
                     id=c("touch-left","point","touch-right","other-chrom"),strand=c("+","*","-","*")),"annotation.tsv")
v <- data.frame(chrom="chr1",start=c(105,135,175,220,270),end=c(110,145,185,230,285),value=c(-1,0,3,1,.4))
write_tsv(v,"signal.tsv")
heat <- data.frame(v[1:3],A=v$value,B=rev(v$value))
write_tsv(heat,"heat.tsv")
links <- data.frame(chrom="chr1",start=c(190,120,160,101),end=c(195,125,165,104),
                    chrom2="chr1",start2=c(278,225,275,144),end2=c(281,238,288,150),
                    score=c(.7,.177,.95,.1))
write_tsv(links,"links.tsv")
links$strand <- c("+","-","*","+")
links$strand2 <- c("-","+","+","*")
write_tsv(links,"stranded-links.tsv")
