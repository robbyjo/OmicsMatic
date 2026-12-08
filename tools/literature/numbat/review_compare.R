# Run the pinned Numbat functions unmodified on the exact same input ranges.
suppressPackageStartupMessages(library(numbat))
suppressPackageStartupMessages(library(GenomicRanges))
args <- commandArgs(TRUE)
stage <- normalizePath(args[1])
read_tsv <- function(f) read.delim(f, check.names=FALSE, colClasses=c(CHROM="character"))
profiles <- read_tsv(file.path(stage, "profiles.tsv"))
out <- list()
for (i in seq_len(nrow(profiles))) {
  p <- profiles[i,]
  truth <- read_tsv(file.path(stage, "derived", p$truth))
  calls <- read_tsv(file.path(stage, "derived", p$calls))
  keep <- function(d) {
    if (p$state=="all") d else if (p$state=="nonneutral") d[d$cnv_state!="neu",] else d[d$cnv_state==p$state,]
  }
  truth <- keep(truth); calls <- keep(calls)
  gaps <- numbat::gaps_hg38
  if (p$gaps=="none") gaps <- gaps[0,]
  gr <- function(d) GRanges(as.character(d$CHROM), IRanges(d$seg_start,d$seg_end))
  gapgr <- GRanges(as.character(gaps$CHROM),IRanges(gaps$start,gaps$end))
  tx <- setdiff(gr(truth),gapgr); cy <- setdiff(gr(calls),gapgr)
  ch <- sort(unique(c(as.character(seqnames(tx)),as.character(seqnames(cy)))))
  totals <- function(tx,cy) {
    dx <- sum(width(tx)); dy <- sum(width(cy)); tp <- sum(width(intersect(tx,cy))); un <- sum(width(reduce(c(tx,cy))))
    c(truth_bp=as.double(dx),call_bp=as.double(dy),overlap_bp=as.double(tp),union_bp=as.double(un),precision=tp/dy,recall=tp/dx,jaccard=tp/un)
  }
  both <- totals(tx,cy)
  src <- c(numbat:::evaluate_calls(truth,calls,gaps=gaps),jaccard=numbat:::compare_segs(truth,calls,gaps=gaps))
  stopifnot(isTRUE(all.equal(unname(both[5:7]),unname(src))))
  record <- function(chr, vals) data.frame(profile=p$profile, CHROM=chr,as.list(vals),check.names=FALSE)
  out[[length(out)+1L]] <- record("ALL",both)
  for (k in ch) out[[length(out)+1L]] <- record(k,totals(tx[seqnames(tx)==k],cy[seqnames(cy)==k]))
}
options(digits=17)
write.table(do.call(rbind,out),file.path(stage,"original.tsv"),quote=FALSE,sep="\t",row.names=FALSE)
