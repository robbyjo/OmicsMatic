# Compare grouped letterFrequency and subseq with the native exon-gc table, including zero-width DNA.
suppressPackageStartupMessages(library(Biostrings))
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
dna <- readDNAStringSet(args[1])
names(dna) <- sub(" .*", "", names(dna))
ranges <- read.delim(args[2], stringsAsFactors=FALSE, check.names=FALSE)
native <- read.delim(args[3], stringsAsFactors=FALSE, check.names=FALSE)
pieces <- subseq(dna[ranges$chrom], start=ranges$start, end=ranges$end)
counts <- letterFrequency(pieces, letters=c("A", "T", "G", "C"))
gc <- as.numeric(letterFrequency(pieces, letters="GC"))
total <- as.numeric(letterFrequency(pieces, letters="ATGC"))
fraction <- gc / total
stopifnot(identical(native[,names(ranges)], ranges),
          identical(native$length, ranges$end-ranges$start),
          identical(native$width, width(pieces)),
          all(as.matrix(native[,colnames(counts)]) == counts),
          all(native$GC == gc), all(native$ATGC == total),
          identical(native$gc_fraction, fraction), identical(native$gc_rounded, round(fraction, 2)))
cat(as.character(packageVersion("Biostrings")), nrow(native), sum(is.nan(fraction)),
    sum(width(pieces) == 0), sum(total < width(pieces)), sep="\t")
