# Original Bioconductor getSeq on the named human provider and its public coordinate inputs.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 1L)
w <- normalizePath(args[1])
suppressPackageStartupMessages(library(BSgenome.Hsapiens.UCSC.hg19))
genome <- BSgenome.Hsapiens.UCSC.hg19
stopifnot(as.character(packageVersion("BSgenome.Hsapiens.UCSC.hg19")) == "1.4.3")
stopifnot(length(seqnames(genome)) == 93L || length(seqnames(genome)) == 298L)
control_dir <- file.path(w, "cases")
original_dir <- file.path(w, "original")
stopifnot(!dir.exists(control_dir), !dir.exists(original_dir))
dir.create(control_dir)
dir.create(original_dir)
axis <- function(name,chrom,start,end,strand) {
    data.frame(name=as.character(name),chrom=as.character(chrom),start=as.integer(start),
               end=as.integer(end),strand=as.character(strand),stringsAsFactors=FALSE)
}
write_tsv <- function(x,path) {
    data.table::fwrite(x,path,sep="\t",quote=FALSE,eol="\n",na="")
}
ranges_for <- function(x) {
    gr <- GRanges(x$chrom, IRanges(x$start, x$end), strand=x$strand)
    names(gr) <- x$name
    gr
}
outcomes <- list()
extract <- function(key,x) {
    write_tsv(x,file.path(control_dir,paste0(key,".tsv")))
    y <- tryCatch(getSeq(genome,ranges_for(x)),error=function(e)e)
    if (inherits(y,"error")) {
        outcomes[[key]] <<- list(status="error",message=conditionMessage(y))
        return(NULL)
    }
    stopifnot(length(y)==nrow(x), identical(as.character(names(y)), x$name))
    out <- x
    out$sequence <- as.character(y)
    write_tsv(out,file.path(original_dir,paste0(key,".tsv")))
    outcomes[[key]] <<- list(status="complete",rows=nrow(x),bases=sum(as.double(width(y))))
    y
}
p <- read.delim(gzfile(file.path(w,"references","peaks.bed.gz")),check.names=FALSE)
pc <- paste0("chr",p[["#Chr"]])
stopifnot(nrow(p)==277128L,length(unique(pc))==22L,anyDuplicated(p$Peak)==0L)
study <- axis(p$Peak,pc,p$Pos_Left,p$Pos_Right,"*")
sequences <- extract("study",study)

# Explicitly test whether these source columns follow BED or one-based closed coordinates.
# Recompare all reported numeric values, preserving discrepant source rows privately.
gc_for <- function(y) {
    f <- letterFrequency(y,c("G","C","N"))
    gc <- rowSums(f[,1:2,drop=FALSE])
    data.frame(total=100*gc/width(y),canonical=100*gc/(width(y)-f[,3]),unknown=f[,3])
}
one <- gc_for(sequences)
bed_gr <- GRanges(pc,IRanges(p$Pos_Left+1L,p$Pos_Right))
bed <- gc_for(getSeq(genome,bed_gr))
gc_results <- data.frame(peak=p$Peak,source_gc_percent=p$GC,closed_total=one$total,
                         closed_acgt=one$canonical,closed_unknown=one$unknown,
                         bed_total=bed$total,bed_acgt=bed$canonical,bed_unknown=bed$unknown)
write_tsv(gc_results,file.path(w,"gc-by-peak.tsv"))
tolerance <- 0.000051
compare <- function(computed) {
    delta <- abs(computed-p$GC)
    list(defined=sum(is.finite(delta)),matches=sum(delta<=tolerance,na.rm=TRUE),
         differences=sum(delta>tolerance,na.rm=TRUE),max_abs_difference=max(delta,na.rm=TRUE))
}
study_counts <- list(input_rows=nrow(p),chromosomes=length(unique(pc)),
    genomic_bases=sum(as.double(width(sequences))),ambiguous_bases=sum(one$unknown),
    intervals_with_N=sum(one$unknown>0),source_GC_unit="percent",absolute_tolerance=tolerance,
    closed_total=compare(one$total),closed_acgt=compare(one$canonical),
    bed_total=compare(bed$total),bed_acgt=compare(bed$canonical),
    pilot=list(row_indices="1, 212, ... by 211",rows=length(seq(1L,nrow(p),by=211L))))
n <- unname(seqlengths(genome)["chr1"])
invisible(extract("strands",axis(c("duplicate","duplicate","","mitochondrion","N","empty-inner","empty-upper","empty-first"),
   c("chr1","chr1","chr22","chrM","chr1","chr1","chr1","chr1"),
   c(9997L,9997L,17000001L,3L,1L,100L,n+1L,1L),
   c(10009L,10009L,17000007L,18L,7L,99L,n,0L),c("+","-","-","-","+","+","-","+"))))
invisible(extract("stars",axis(c("b","a"),c("chr2","chr1"),c(100001L,100001L),c(100015L,100015L),c("*","*"))))
invisible(extract("empty",axis(character(),character(),integer(),integer(),character())))
bad <- list("mixed-stars"=axis(c("a","b"),"chr1",50L,52L,c("*","-")),
            "unknown"=axis("a","chrUNKNOWN",1L,1L,"+"),
            "left-outside"=axis("a","chr1",0L,0L,"+"),
            "right-outside"=axis("a","chr1",n+1L,n+1L,"-"),
            "empty-outside"=axis("a","chr1",n+2L,n+1L,"+"),
            "reversed"=axis("a","chr1",52L,50L,"+"))
for (k in names(bad)) invisible(extract(k,bad[[k]]))
packages <- c("BSgenome","BSgenome.Hsapiens.UCSC.hg19","Biostrings","GenomicRanges","GenomeInfoDb","IRanges","rtracklayer")
versions <- setNames(lapply(packages,function(n) {
    d <- utils::packageDescription(n)
    list(version=d$Version,license=d$License,git_branch=d$git_branch,git_last_commit=d$git_last_commit)
}),packages)
j <- list(paper="P139",provider="BSgenome.Hsapiens.UCSC.hg19",r=R.version.string,packages=versions,
          study=study_counts,controls=outcomes)
jsonlite::write_json(j,file.path(w,"P139-ORIGINAL.json"),pretty=TRUE,auto_unbox=TRUE,digits=17,null="null")
