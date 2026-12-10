# Independent reference using the exported Bioconductor APIs.
# Usage: Rscript runtime_reference.R INPUT PLAIN_CHAIN EXCLUDE OUT
args <- commandArgs(TRUE)
suppressPackageStartupMessages(library(rtracklayer))
tab <- read.delim(args[1], colClasses="character", check.names=FALSE, quote="",
                  comment.char="", na.strings=character(), row.names=NULL)
meta <- setdiff(names(tab), c("id","chrom","start","end","strand"))
x <- GRanges(seqnames=tab$chrom, ranges=IRanges(as.integer(tab$start),as.integer(tab$end)), strand=tab$strand)
names(x) <- tab$id
if (length(meta)) mcols(x) <- DataFrame(tab[,meta,drop=FALSE], check.names=FALSE)
ch <- if (args[3]=="_") import.chain(args[2]) else import.chain(args[2], exclude=if (args[3]=="none") "\t" else args[3])
answer <- liftOver(x, ch)
if (!identical(names(answer), names(x))) stop("Input group name identity lost")
out <- args[4]
old <- options(scipen=999)
write_table <- function(data, name) write.table(data, file.path(out,name), sep="\t",quote=FALSE,row.names=FALSE)
rows <- lapply(seq_along(answer), function(j) {
    h <- answer[[j]]
    if (!length(h)) return(NULL)
    data.frame(input_row=j, id=tab$id[j], hit=seq_along(h), chrom=as.character(seqnames(h)),
               start=start(h), end=end(h), strand=as.character(strand(h)), as.data.frame(mcols(h)),
               check.names=FALSE)
})
result <- do.call(rbind,rows)
if (is.null(result)) {
    keys <- c("input_row","id","hit","chrom","start","end","strand",meta)
    result <- as.data.frame(setNames(replicate(length(keys), character(), simplify=FALSE), keys),
                            check.names=FALSE)
}
write_table(result,"ranges.tsv")
write_table(data.frame(input_row=seq_len(nrow(tab)), id=tab$id, mappings=as.integer(elementNROWS(answer))),
            "counts.tsv")
options(old)
