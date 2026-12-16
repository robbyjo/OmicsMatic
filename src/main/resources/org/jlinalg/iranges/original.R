# Original IRanges / GenomicRanges operations on explicitly indexed integer ranges.
args <- commandArgs(trailingOnly=TRUE)
if (length(args) %% 2L != 0L) stop("Worker options must be name/value pairs")
opt <- setNames(as.list(args[seq(2L,length(args),by=2L)]),
                sub("^--","",args[seq(1L,length(args),by=2L)]))
options(warn=1, scipen=999)
if (!is.null(opt$library)) .libPaths(c(opt$library,.libPaths()))
qualified <- c("2.40.0"="1.58.0","2.42.0"="1.60.0")

require_version <- function(pkg, expected) {
    ok <- tryCatch(requireNamespace(pkg,quietly=TRUE),error=function(e) FALSE)
    found <- if (ok) as.character(utils::packageVersion(pkg)) else "unavailable"
    if (!identical(found,expected)) {
        cat("SKIP3. Install ",pkg," ",expected," in the R library supplied to --r-library. Found ",
            found,". Check --rscript and --runtime-version.\n",file=stderr(),sep="")
        quit(status=3L)
    }
}

read_table <- function(path) {
    con <- if (endsWith(path,".gz")) gzfile(path,"rt",encoding="UTF-8") else file(path,"rt",encoding="UTF-8")
    on.exit(close(con))
    head <- readLines(con,n=1L,warn=FALSE)
    if (length(head)!=1L || !nzchar(head)) stop("Missing TSV header in ",basename(path))
    cols <- strsplit(head,"\t",fixed=TRUE)[[1L]]
    if (anyDuplicated(cols)) stop("Duplicate column in ",basename(path))
    body <- readLines(con,warn=FALSE)
    if (!length(body)) return(as.data.frame(setNames(lapply(cols,function(z) character()),cols),check.names=FALSE))
    sentinel <- strsplit(paste0(body,"\t."),"\t",fixed=TRUE)
    if (any(lengths(sentinel)!=length(cols)+1L)) stop("A row has the wrong number of TSV fields in ",basename(path))
    result <- lapply(seq_along(cols),function(i) vapply(sentinel,"[[",character(1L),i))
    as.data.frame(setNames(result,cols),check.names=FALSE,stringsAsFactors=FALSE)
}

int_field <- function(x,label,lower=-2147483647) {
    if (any(!grepl("^[+-]?[0-9]+$",x))) stop("Expected integer ",label)
    num <- suppressWarnings(as.numeric(x))
    if (any(!is.finite(num) | num<lower | num>2147483647)) stop("Out-of-range R integer ",label)
    as.integer(num)
}

read_ranges <- function(path) {
    tab <- read_table(path)
    bare <- identical(names(tab),c("id","start","end"))
    genomic <- identical(names(tab),c("id","seqnames","start","end","strand"))
    if (!bare && !genomic) stop("Use columns id/start/end or id/seqnames/start/end/strand in ",basename(path))
    if (any(!nzchar(trimws(tab$id)))) stop("Supply a nonblank ID on each row")
    tab$start <- int_field(tab$start,"start")
    tab$end <- int_field(tab$end,"end")
    widths <- as.double(tab$end)-as.double(tab$start)+1
    if (any(widths<0 | widths>2147483647)) stop("Range width is negative or exceeds the R integer range")
    if (genomic) {
        if (any(!nzchar(trimws(tab$seqnames))) || any(!tab$strand %in% c("+","-","*")))
            stop("Supply nonblank seqnames and a +, - or * strand")
        require_version("GenomicRanges",unname(qualified[opt$version]))
    }
    obj <- IRanges::IRanges(start=tab$start,end=tab$end)
    if (genomic) obj <- GenomicRanges::GRanges(seqnames=tab$seqnames,ranges=obj,strand=tab$strand)
    S4Vectors::mcols(obj)$source_row <- seq_len(nrow(tab))
    list(obj=obj,tab=tab,genomic=genomic)
}

write_tsv <- function(x,name) {
    utils::write.table(x,file=file.path(opt$out,name),sep="\t",row.names=FALSE,col.names=TRUE,
                       quote=FALSE,na="NA",fileEncoding="UTF-8")
}

warn <- function(text) cat("WARNING. ",text,"\n",sep="")

overlaps <- function() {
    q <- read_ranges(opt$query)
    s <- read_ranges(opt$subject)
    if (q$genomic!=s$genomic) stop("Use matching query/subject range schemas")
    kwargs <- list(query=q$obj,subject=s$obj,type=opt$type,maxgap=int_field(opt$maxgap,"maxgap",-1),
                   minoverlap=int_field(opt$minoverlap,"minoverlap",0))
    if (!opt$type %in% c("any","start","end","within","equal")) stop("Unsupported overlap type")
    if (q$genomic) kwargs$ignore.strand <- identical(opt$ignore,"true")
    if (nrow(q$tab) && nrow(s$tab)) {
        gap <- as.double(kwargs$maxgap)
        g <- max(0,gap)
        for (z in list(q$tab,s$tab)) {
            lo <- as.double(z$start)
            hi <- as.double(z$end)
            if (kwargs$minoverlap>0) {
                keep <- hi-lo+1>=kwargs$minoverlap
                lo <- lo[keep]
                hi <- hi[keep]
            }
            bounds <- numeric()
            if (kwargs$type=="any" && kwargs$minoverlap==0L)
                bounds <- c(gap+1,lo-(gap+1),hi+(gap+1))
            if (kwargs$type %in% c("start","equal")) bounds <- c(bounds,lo+g)
            if (kwargs$type %in% c("end","equal")) bounds <- c(bounds,hi-g)
            if (kwargs$minoverlap==0L && kwargs$type=="start") bounds <- c(bounds,lo-g-1)
            if (kwargs$minoverlap==0L && kwargs$type=="end") bounds <- c(bounds,hi+g+1)
            if (any(bounds < -2147483648 | bounds > 2147483647))
                stop("NCList search bounds would overflow signed integer arithmetic")
        }
    }
    hit <- do.call(IRanges::findOverlaps,kwargs)
    qi <- S4Vectors::queryHits(hit)
    si <- S4Vectors::subjectHits(hit)
    ord <- order(qi,si,method="radix")
    qi <- qi[ord]
    si <- si[ord]
    width <- pmax(0,pmin(as.double(q$tab$end[qi]),s$tab$end[si])-pmax(as.double(q$tab$start[qi]),s$tab$start[si])+1)
    h <- data.frame(query_index=qi,subject_index=si,query_id=q$tab$id[qi],subject_id=s$tab$id[si],
                    overlap_width=width)
    count <- do.call(IRanges::countOverlaps,kwargs)
    names(kwargs)[1:2] <- c("x","ranges")
    selected <- do.call(IRanges::subsetByOverlaps,kwargs)
    chosen <- S4Vectors::mcols(selected)$source_row
    if (!identical(as.integer(count),tabulate(qi,nbins=nrow(q$tab))) ||
        !identical(as.integer(chosen),which(count>0))) stop("Original overlap, count and subset products disagree")
    write_tsv(h,"hits.tsv")
    write_tsv(data.frame(query_index=seq_len(nrow(q$tab)),query_id=q$tab$id,hits=count),"counts.tsv")
    write_tsv(q$tab[chosen,,drop=FALSE],"subset.tsv")
    if (!length(qi)) warn("Original findOverlaps returned zero hits. Review sequence names, strand and overlap criteria.")
    c(query=nrow(q$tab),subject=nrow(s$tab),hits=length(qi),subset=length(chosen))
}

change_ranges <- function() {
    input <- read_ranges(opt$input)
    x <- input$obj
    if (identical(opt$operation,"resize")) {
        width <- int_field(opt$width,"width",0)
        if (!opt$fix %in% c("start","end","center")) stop("Use fix start, end or center")
        args <- list(x=x,width=width,fix=opt$fix)
        if (input$genomic) args$ignore.strand <- identical(opt$ignore,"true")
        changed <- do.call(IRanges::resize,args)
    } else {
        up <- int_field(opt$upstream,"upstream",0)
        down <- int_field(opt$downstream,"downstream",0)
        changed <- IRanges::promoters(x,upstream=up,downstream=down)
    }
    starts <- IRanges::start(changed)
    ends <- IRanges::end(changed)
    if (anyNA(starts) || anyNA(ends)) stop("Original range transformation produced an unrepresentable R integer endpoint")
    result <- input$tab
    result$start <- starts
    result$end <- ends
    if (!is.null(opt$seqlengths)) {
        if (!input$genomic) stop("--seqlengths requires genomic range input")
        sizes <- read_table(opt$seqlengths)
        if (!identical(names(sizes),c("seqnames","length")) || any(!nzchar(trimws(sizes$seqnames))) ||
            anyDuplicated(sizes$seqnames)) stop("Use unique seqnames and length columns in --seqlengths")
        sizes$length <- int_field(sizes$length,"sequence length",1)
        lev <- GenomeInfoDb::seqlevels(changed)
        if (any(!lev %in% sizes$seqnames)) stop("A sequence is missing from --seqlengths")
        GenomeInfoDb::seqlengths(changed) <- setNames(sizes$length[match(lev,sizes$seqnames)],lev)
        bad <- GenomicRanges:::get_out_of_bound_index(changed)
        if (length(bad)) {
            result <- result[-bad,,drop=FALSE]
            warn(paste(length(bad),"promoter range(s) outside the supplied chromosome lengths were removed."))
        }
    }
    write_tsv(result,"ranges.tsv")
    if (!nrow(result)) warn("The original transformation returned zero rows. Review inputs and any supplied sequence lengths.")
    c(input=nrow(input$tab),result=nrow(result))
}

tryCatch({
    require_version("IRanges",opt$version)
    counts <- withCallingHandlers(if (opt$operation=="overlaps") overlaps() else change_ranges(),
        warning=function(w){warn(conditionMessage(w));invokeRestart("muffleWarning")})
    versions <- c(R=as.character(getRversion()),IRanges=as.character(utils::packageVersion("IRanges")),
                  S4Vectors=as.character(utils::packageVersion("S4Vectors")),
                  BiocGenerics=as.character(utils::packageVersion("BiocGenerics")))
    if (isNamespaceLoaded("GenomicRanges"))
        versions <- c(versions,GenomicRanges=as.character(utils::packageVersion("GenomicRanges")))
    write_tsv(data.frame(field=c(names(versions),names(counts)),value=c(versions,as.character(counts))),"runtime.tsv")
},error=function(e){
    cat("FAIL2. ",conditionMessage(e),". Check the supplied TSV, coordinate range and operation options.\n",
        file=stderr(),sep="")
    quit(status=2L)
})
