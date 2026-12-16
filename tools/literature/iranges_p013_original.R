# Evaluate the eight released coordinate expressions, stopping before getSeq().
args <- commandArgs(trailingOnly=TRUE)
if (length(args) != 5) stop("Expected author directory, prepared directory, output, IRanges and GenomicRanges versions")
suppressPackageStartupMessages(library(GenomicRanges))
if (as.character(packageVersion("IRanges")) != args[4] ||
    as.character(packageVersion("GenomicRanges")) != args[5]) stop("Wrong original runtime")
author <- normalizePath(args[1]); prep <- normalizePath(args[2]); output <- args[3]
if (!dir.create(output, recursive=TRUE)) stop("Output already exists")
script <- parse(file.path(author, "motifs_on_nucs.R"))
original <- new.env(parent=globalenv())
for (x in script) {
    if (is.call(x) && identical(x[[1]],as.name("<-")) &&
        is.call(x[[3]]) && identical(x[[3]][[1]],as.name("function")) &&
        as.character(x[[2]]) %in% c("plot_motif","plot_heatmap")) eval(x,original)
}
sizes <- read.delim(file.path(prep,"seqlengths.tsv"),stringsAsFactors=FALSE)
sizes <- setNames(sizes$length,sizes$seqnames)
jobs <- read.delim(file.path(prep,"jobs.tsv"),stringsAsFactors=FALSE)
write_ranges <- function(r, ids, path) {
    tab <- data.frame(id=ids,seqnames=as.character(seqnames(r)),start=start(r),
                      end=end(r),strand=as.character(strand(r)))
    write.table(tab,path,sep="\t",quote=FALSE,row.names=FALSE)
}
for (j in seq_len(nrow(jobs))) {
    job <- jobs[j,]
    env <- new.env(parent=original)
    env$seq_path <- job$file
    env$ext <- job$flank
    expr <- as.list(body(if (job$flank==500) original$plot_heatmap else original$plot_motif))[-1]
    if (length(expr)<9 || !grepl("getSeq",deparse(expr[[9]])[1])) stop("Unexpected author function")
    for (i in seq_len(4)) eval(expr[[i]],env)
    order <- seqlevels(env$regions_seq_positive)
    if (any(!order %in% names(sizes))) stop("Missing named mm9 sequence")
    # The authors' private ChromInfo.txt sort is unavailable. Supply each observed
    # sequence's authentic UCSC length in the sorted seqlevels of this object.
    env$chrom_sizes <- unname(sizes[order])
    for (i in 5:8) eval(expr[[i]],env)
    region <- env$regions_flank_positive_ext
    keep <- setdiff(seq_len(nrow(env$regions)),env$idx)
    if (!all(width(env$regions_seq_positive)==2L) || !all(width(region)==2*env$ext)) stop(job$case)
    write_ranges(region,paste0("row",keep),file.path(output,paste0(job$case,".tsv")))
    message(job$case," input=",nrow(env$regions)," retained=",length(keep))
}
chosen <- read.delim(file.path(prep,"width160","one-base.tsv"),stringsAsFactors=FALSE)
gr <- GRanges(chosen$seqnames, IRanges(chosen$start,chosen$end), strand=chosen$strand)
centered <- resize(gr,width=160L,fix="center")
write_ranges(centered,chosen$id,file.path(output,"width160.tsv"))
writeLines(c(R.version.string,paste("IRanges",packageVersion("IRanges")),
             paste("GenomicRanges",packageVersion("GenomicRanges"))),file.path(output,"runtime.txt"))
