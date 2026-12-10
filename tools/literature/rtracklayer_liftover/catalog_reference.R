# SPDX-License-Identifier: GPL-3.0-or-later
# Run the archived vignette unchanged. Compare its full S4 result to the adapter.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)%in%c(2,3))
suppressPackageStartupMessages(library(liftOver))
# GenomeInfoDb 1.38 points at a retired UCSC hostname. Its public mirror option
# preserves the upstream sequence-name mapping and supports a local reference mirror.
options(UCSC.goldenPath.url=Sys.getenv("LIFTOVER_UCSC_GOLDENPATH",
                                    "https://hgdownload.soe.ucsc.edu/goldenPath"))
script <- file.path(args[1],"inst","doc","liftov.R")
stopifnot(digest::digest(file=script,algo="sha256")=="f94c3b08a6d0ffaa9a79afc97efd26505f635d03c4990d636f6424cba7ef5713")
e <- new.env(parent=.GlobalEnv)
sys.source(script,envir=e)
out <- args[2]
tab <- function(x,name) write.table(x,file=file.path(out,name),sep="\t",quote=FALSE,row.names=FALSE,na="NA")
ids <- as.character(mcols(e$cur)$SNPS)
stopifnot(!any(grepl("[\t\r\n]",ids)))
grouped <- rtracklayer::liftOver(e$cur,e$ch)
counts <- as.integer(lengths(grouped))
tab(data.frame(id=seq_along(e$cur),chrom=as.character(seqnames(e$cur)),start=start(e$cur),
               end=end(e$cur),strand=as.character(strand(e$cur)),snp=ids),"input.tsv")
idx <- rep(seq_along(e$cur),counts)
tab(data.frame(input_row=idx,id=idx,hit=sequence(counts),chrom=as.character(seqnames(e$cur19)),
               start=start(e$cur19),end=end(e$cur19),strand=as.character(strand(e$cur19)),
               snp=as.character(mcols(e$cur19)$SNPS)),"expected.tsv")
tab(data.frame(input_row=seq_along(counts),id=seq_along(counts),mappings=counts),"counts.tsv")
tab(data.frame(SNPS=setdiff(mcols(e$cur)$SNPS,mcols(e$cur19)$SNPS)),"lost.tsv")
if(length(args)==3) {
    observed <- readRDS(args[3])
    stopifnot(identical(observed,e$cur19),identical(mcols(observed),mcols(e$cur19)))
    tab(data.frame(s4_identical=TRUE,all_metadata_identical=TRUE,metadata_columns=ncol(mcols(observed)),
                   final_genome=unique(genome(observed)),records=length(observed)),"s4-check.tsv")
}
