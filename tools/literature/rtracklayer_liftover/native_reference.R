args <- commandArgs(trailingOnly=TRUE)
suppressPackageStartupMessages(library(rtracklayer))
stopifnot(length(args)==2L)
design <- read.delim(args[1], colClasses="character", quote="", check.names=FALSE, na.strings=NULL)
dir.create(args[2], recursive=FALSE)
for (i in seq_len(nrow(design))) {
  d <- design[i,]
  out <- file.path(args[2], d$case)
  dir.create(out)
  x <- read.delim(d$input, colClasses="character", check.names=FALSE, quote="", na.strings=NULL)
  gr <- GRanges(x$chrom,IRanges(as.integer(x$start),as.integer(x$end)),strand=x$strand)
  names(gr) <- x$id
  extras <- setdiff(names(x),c("id","chrom","start","end","strand"))
  for (key in extras) mcols(gr)[[key]] <- x[[key]]
  exclude <- if (d$exclude=="none") "\t" else d$exclude
  chain <- rtracklayer::import.chain(d$chain, exclude=exclude)
  z <- rtracklayer::liftOver(gr,chain)
  stopifnot(length(z)==nrow(x))
  count <- elementNROWS(z)
  whichInput <- rep(seq_len(nrow(x)),count)
  y <- unlist(z,use.names=FALSE)
  result <- data.frame(input_row=whichInput, id=x$id[whichInput],hit=sequence(count),
                       chrom=as.character(seqnames(y)),start=start(y),end=end(y),strand=as.character(strand(y)),
                       check.names=FALSE,stringsAsFactors=FALSE)
  for (key in extras) result[[key]] <- if (length(y)) mcols(y)[[key]] else character()
  write.table(result,file.path(out,"ranges.tsv"),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
  write.table(data.frame(input_row=seq_len(nrow(x)),id=x$id,mappings=as.integer(count)),file.path(out,"counts.tsv"),
              sep="\t",quote=FALSE,row.names=FALSE)
}
writeLines(c(as.character(packageVersion("rtracklayer")),as.character(packageVersion("IRanges")),
             as.character(packageVersion("GenomicRanges")),R.version.string),file.path(args[2],"versions.txt"))
