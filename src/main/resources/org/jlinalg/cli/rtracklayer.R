# SPDX-License-Identifier: GPL-3.0-or-later
args <- commandArgs(trailingOnly=TRUE)
method <- args[1]
edition <- args[2]
skip <- function(text) {
    writeLines(text, "skip.txt")
    quit(save="no", status=0)
}
if (nzchar(args[3])) {
    if (!dir.exists(args[3])) skip("The supplied --r-library directory is unavailable.")
    .libPaths(c(args[3], .libPaths()))
}
paths <- args[-(1:3)]
need <- c(rtracklayer=edition)
if (method == "pausing") need <- c(need, GenomicAlignments="1.38.2")
for (p in names(need)) {
    if (!requireNamespace(p, quietly=TRUE)) skip(paste("Install", p, need[[p]], "and its dependencies."))
    current <- as.character(packageVersion(p))
    if (current != need[[p]]) skip(sprintf("%s %s is installed. This operation requires %s.", p, current, need[[p]]))
}
suppressPackageStartupMessages(library(rtracklayer))
options(digits=17)
write_tsv <- function(x, file, append=FALSE) {
    write.table(x, file=file, sep="\t", quote=FALSE, row.names=FALSE, col.names=!append, append=append, na="NA")
}
write_tsv(data.frame(package=c("R",names(need)), version=c(as.character(getRversion()),unname(need))), "versions.tsv")
result <- function(filename) file.path("pending", filename)
summary_row <- function(...) write_tsv(data.frame(...), result("summary.tsv"))
notes <- character()
warn <- function(message) notes <<- unique(c(notes, message))

table_in <- function(path, columns, extra=FALSE) {
    d <- read.delim(path, header=TRUE, sep="\t", quote="", comment.char="", check.names=FALSE,
                    colClasses="character", na.strings=character(), fill=FALSE, row.names=NULL)
    if (anyDuplicated(names(d)) || !all(columns %in% names(d)) || (!extra && !setequal(columns,names(d))))
        stop("Expected table columns: ",paste(columns,collapse=", "))
    if (any(vapply(d[columns], function(x) any(is.na(x) | !nzchar(x)), logical(1)))) stop("Missing required value in ", path)
    d
}
position <- function(x) {
    n <- suppressWarnings(as.integer(x))
    if (any(!grepl("^[0-9]+$",x) | is.na(n) | n < 1L)) stop("Expected positive 32-bit one-based coordinates")
    n
}
ranges <- function(chrom, a, b, orientation) {
    a <- position(a)
    b <- position(b)
    if (any(a>b) || any(!orientation %in% c("+","-","*"))) stop("Check interval endpoints and strand (+, -, or *)")
    GRanges(chrom, IRanges(a,b), strand=orientation)
}
read_regions <- function(path) {
    d <- table_in(path,c("id","chrom","start","end","strand"))
    gr <- ranges(d$chrom,d$start,d$end,d$strand)
    gr$id <- d$id
    gr
}
chain_file <- function(path) {
    con <- file(path,"rb")
    magic <- readBin(con,"raw",2L)
    close(con)
    if (!identical(magic,as.raw(c(31,139)))) return(path)
    # import.chain expects an uncompressed file path.
    plain <- tempfile(fileext=".chain")
    input <- gzfile(path,"rb")
    output <- file(plain,"wb")
    on.exit({close(input);close(output)})
    repeat {
        chunk <- readBin(input,"raw",1048576L)
        if (!length(chunk)) break
        writeBin(chunk,output)
    }
    plain
}
read_bw <- function() {
    bw <- BigWigFile(paths[1])
    if (length(paths)==1L) return(import.bw(bw))
    query <- read_regions(paths[2])
    dict <- seqinfo(bw)
    bad <- setdiff(as.character(seqnames(query)),seqlevels(dict))
    if (length(bad)) stop("Unknown BigWig chromosome: ",bad[1])
    if (any(end(query)>seqlengths(dict)[as.character(seqnames(query))])) stop("Query exceeds BigWig chromosome length")
    if (!length(query)) return(GRanges(score=numeric()))
    strand(query) <- "*"
    import.bw(bw,which=reduce(query))
}
perform <- function() {
    if (method=="import") {
        gr <- read_bw()
        file <- result("signal.tsv")
        write_tsv(data.frame(chrom=character(),start=integer(),end=integer(),score=numeric()),file)
        if (length(gr)) {
            for (first in seq.int(1L,length(gr),by=100000L)) {
                i <- seq.int(first,min(first+99999,length(gr)))
                piece <- gr[i]
                write_tsv(data.frame(chrom=as.character(seqnames(piece)),start=start(piece),end=end(piece),
                          score=piece$score),file,TRUE)
            }
        } else warn("No signal intervals were returned. Check the requested loci, assembly and coverage.")
        summary_row(signal_intervals=length(gr))
    } else if (method=="pausing") {
        d <- table_in(paths[2],c("id","chrom","strand","tss_start","tss_end","body_start","body_end"))
        if (!nrow(d)) stop("Supply one or more paired TSS and gene-body regions.")
        tss <- ranges(d$chrom,d$tss_start,d$tss_end,d$strand)
        body <- ranges(d$chrom,d$body_start,d$body_end,d$strand)
        bw <- import.bw(BigWigFile(paths[1]))
        count <- function(features) {
            obj <- GenomicAlignments::summarizeOverlaps(features,bw,mode="IntersectionNotEmpty",
                                                        BPPARAM=BiocParallel::SerialParam())
            as.integer(SummarizedExperiment::assay(obj,"counts")[,1L])
        }
        out <- data.frame(id=d$id,tss_width=width(tss),body_width=width(body),
                          tss_count=count(tss),body_count=count(body))
        write_tsv(out,result("counts.tsv"))
        if (any(out$tss_count==0 | out$body_count==0))
            warn("At least one region has zero assigned intervals. The study formula adds one to both counts.")
        summary_row(genes=nrow(d),signal_intervals=length(bw))
    } else {
        atlas <- method=="atlas-snps"
        if (atlas) {
            d <- table_in(paths[2],c("RS","CHR","POS"),extra=TRUE)
            reserved <- c("rsid","chr","pos","CHR_hg19","POS_hg19","chr_hg38","pos_hg38")
            if (any(reserved %in% names(d))) stop("Input includes columns reserved for the atlas output")
            q <- ranges(d$CHR,d$POS,d$POS,rep("*",nrow(d)))
            q$id <- d$RS
        } else q <- read_regions(paths[2])
        plain <- chain_file(paths[1])
        if (plain!=paths[1]) on.exit(unlink(plain))
        lifted <- liftOver(q,import.chain(plain))
        n <- lengths(lifted)
        if (length(n)!=length(q)) stop("Invalid liftOver query count")
        write_tsv(data.frame(input_row=seq_along(q),id=q$id,chrom=as.character(seqnames(q)),
                  start=start(q),end=end(q),strand=as.character(strand(q)),mappings=n),result("queries.tsv"))
        hits <- unlist(lifted,use.names=FALSE)
        rows <- rep(seq_along(q),n)
        mapped <- data.frame(input_row=rows,id=q$id[rows],chrom=as.character(seqnames(hits)),
                             start=start(hits),end=end(hits),strand=as.character(strand(hits)))
        write_tsv(mapped,result("mappings.tsv"))
        if (atlas) {
            unique_hits <- mapped[n[rows]==1L,,drop=FALSE]
            names(d)[match(c("RS","CHR","POS"), names(d))] <- c("rsid","CHR_hg19","POS_hg19")
            kept <- data.frame(rsid=unique_hits$id,chr_hg38=unique_hits$chrom,pos_hg38=unique_hits$start)
            joined <- merge(d,kept,by="rsid",all.x=TRUE)
            write_tsv(joined,result("atlas-snps.tsv"))
            if (anyDuplicated(d$rsid)) warn("Repeated rsIDs may expand the atlas left join or share coordinates. Inspect queries.tsv and mappings.tsv by input_row.")
        }
        if (any(n!=1L)) warn("Some intervals have zero or multiple mappings. Inspect queries.tsv and mappings.tsv. The atlas join selects exactly one mapping per source interval before matching rsIDs.")
        summary_row(queries=length(q),unmapped=sum(n==0L),unique=sum(n==1L),multiple=sum(n>1L),mapped_intervals=length(hits))
    }
}
withCallingHandlers(perform(), warning=function(w) warn(conditionMessage(w)))
if (length(notes)) writeLines(c("# rtracklayer warnings","",paste("-",notes)), "WARNINGS.md")
