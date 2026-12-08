# Original riboWaltz release workflow. Coordinates refer to the forward transcript.
a <- commandArgs(TRUE); out <- a[1]
if (dir.exists(a[2])) .libPaths(c(a[2],.libPaths()))
notes <- character()
note <- function(x)notes <<- unique(c(notes,x))
unavailable <- function(x)stop(structure(list(message=x,call=NULL),class=c("unavailable","error","condition")))
emit <- function(x,name)data.table::fwrite(x,file.path(out,name),sep="\t",na="NA",quote=FALSE)
ids <- function(x)as.character(x)
required <- function(x,keys,what){
    if (!all(keys %in% names(x)) || anyDuplicated(names(x)) || !nrow(x))stop(paste("Supply a nonempty",what,"with unique headers including",paste(keys,collapse=", ")))
}
symbols <- function(v,what){
    if(anyNA(v)||any(!nzchar(trimws(v)))||any(grepl("[\t\r\n]",v)))stop(paste("Supply nonempty identifiers in",what))
}
whole <- function(v,what){
    if(!is.numeric(v)||anyNA(v)||any(!is.finite(v))||any(v!=trunc(v))||any(v<0)||any(v>.Machine$integer.max))
        stop(paste("Expected nonnegative integer coordinates or lengths for",what))
}
from_table <- function(path,chars){
    h <- names(fread(file=path,nrows=0L,check.names=FALSE,showProgress=FALSE))
    fread(file=path,check.names=FALSE,colClasses=list(character=intersect(chars,h)),showProgress=FALSE)
}
source_capture <- function(expr) {
    log_lines <- capture.output(result <- force(expr),type="output")
    if(length(log_lines))cat(log_lines,sep="\n")
    removed <- grep("reads removed:",log_lines,value=TRUE,fixed=TRUE)
    if(length(removed))for(s in removed)note(trimws(s))
    result
}
main <- function(){
    if(!requireNamespace("riboWaltz",quietly=TRUE)||as.character(packageVersion("riboWaltz"))!="2.0")
        unavailable("Install riboWaltz release 2.0 and its imports, then point --r-library to the installed library.")
    suppressPackageStartupMessages(library(data.table)); setDTthreads(1L)
    ann <- if(a[6]=="gtf"){
        if(!"makeTxDbFromGFF" %in% getNamespaceExports("GenomicFeatures"))
            unavailable("Original riboWaltz GTF import needs GenomicFeatures exporting makeTxDbFromGFF. Use a compatible release or provide --annotation TSV.")
        riboWaltz::create_annotation(gtfpath=a[5])
    }else from_table(a[5],"transcript")
    required(ann,c("transcript","l_utr5","l_cds","l_utr3"),"annotation");symbols(ann$transcript,"transcript")
    if(anyDuplicated(ann$transcript))stop("Annotation transcript identifiers must be unique")
    for(k in c("l_utr5","l_cds","l_utr3"))whole(ann[[k]],k)
    if(!"l_tr" %in% names(ann))ann[,l_tr:=as.numeric(l_utr5)+l_cds+l_utr3]
    keys <- c("transcript","end5","end3","length","cds_start","cds_stop"); path <- a[4]
    if(a[3]=="reads"){
        mat <- from_table(path,c("sample","transcript"));required(mat,c("sample",keys),"read table");symbols(mat$sample,"sample");symbols(mat$transcript,"transcript")
        for(k in keys[-1])whole(mat[[k]],k)
        if(any(mat$end5<1L | mat$end3<mat$end5 | mat$length!=mat$end3-mat$end5+1L))stop("Read length must equal end3 - end5 + 1 on 1-based inclusive transcript coordinates")
        ix <- match(mat$transcript,ann$transcript)
        if(all(is.na(ix)))stop("All read transcripts are absent from the annotation. Match transcript identifiers and assembly")
        if(anyNA(ix))note(sprintf("%d read rows use transcripts absent from the annotation. Their supplied CDS positions are retained for the original offset step; the frame summaries use the annotation.",sum(is.na(ix))))
        if(any(mat$cds_start>mat$cds_stop | (mat$cds_start==0 & mat$cds_stop!=0)))stop("Invalid CDS endpoints. Use increasing 1-based coordinates or 0,0 for a noncoding transcript.")
        lo <- ann$l_utr5[ix]+1; hi <- ann$l_utr5[ix]+ann$l_cds[ix];lo[which(lo==1 & hi==0)] <- 0
        conflicts <- sum(mat$cds_start!=lo | mat$cds_stop!=hi,na.rm=TRUE)
        if(conflicts)note(sprintf("%d read CDS coordinates disagree with matching annotations. The original offset and site functions use the CDS endpoints stored with the reads; verify the transcript versions.",conflicts))
        samples <- unique(mat$sample);reads <- split(mat[,c("sample",keys),with=FALSE],by="sample",keep.by=FALSE)[samples]
    }else{
        m <- from_table(path,c("sample","bam"));required(m,c("sample","bam"),"BAM manifest");symbols(m$sample,"sample");symbols(m$bam,"bam")
        if(anyDuplicated(m$sample))stop("Specify one BAM per unique sample")
        paths <- vapply(m$bam,function(z){if(!grepl("^(/|[A-Za-z]:[/\\\\]|\\\\\\\\)",z)) z<-file.path(dirname(path),z);normalizePath(z,mustWork=FALSE)},character(1))
        if(any(!file.exists(paths)))unavailable("A BAM is missing. Restore the BAM named in --bams; relative paths resolve from the manifest directory.")
        if(any(!grepl("\\.bam$",paths)))stop("Supply original transcript-coordinate BAM files with the .bam extension")
        emit(data.table(sample=m$sample,bytes=file.size(paths),md5=unname(tools::md5sum(paths))),"bam-inputs.tsv")
        samples <- m$sample;reads <- setNames(vector("list",length(samples)),samples)
        for(i in seq_along(samples)){
            bn <- sub("\\.bam$","",basename(paths[i]))
            reads[[i]] <- source_capture(riboWaltz::bamtolist(dirname(paths[i]),ann,name_samples=setNames(samples[i],bn),
                                        transcript_align=TRUE,indel_threshold=as.integer(a[14])))[[1L]]
        }
    }
    count <- vapply(reads,nrow,integer(1));if(any(count==0L))stop("A sample has no usable transcript-coordinate footprints after import")
    if(a[7]!="none"){
        settings <- list(data=reads,length_filter_mode=a[7],txt=TRUE,txt_file=file.path(out,"length-filter.tsv"))
        if(a[7]=="periodicity")settings$periodicity_threshold<-as.integer(a[8]) else{
            # Intersect with observed widths before passing the vector. This avoids allocating an unbounded integer interval.
            lens<-sort(unique(unlist(lapply(reads,function(x)x$length),use.names=FALSE)))
            lo <- as.integer(a[9]);hi <- as.integer(a[10]);keep<-lens[lens>=lo & lens<=hi]
            if(!length(keep))stop("The requested length filter admits zero footprints. Change the length range.")
            settings$length_range <- keep
        }
        reads <- source_capture(do.call(riboWaltz::length_filter,settings))
        counts <- fread(settings$txt_file,check.names=FALSE);required(counts,c("sample","final_reads"),"original filtering report")
        if(any(counts$final_reads==0L))stop("The original length filter reported zero retained footprints in a sample. Change the filter; release 2.0 can return that sample's previous list entry.")
    }
    sizes <- vapply(reads,nrow,integer(1));if(any(sizes==0L))stop("The selected filter leaves no footprints in at least one sample")
    start <- a[13]=="true";flank <- as.integer(a[11])
    off <- tryCatch(riboWaltz::psite(reads,flanking=flank,start=start,extremity=a[12],txt=TRUE,txt_file=file.path(out,"best-offset.tsv")),
        error=function(e)stop("Original offset estimation failed. Check reads overlapping the selected anchor, flanking and extremity. ",conditionMessage(e)))
    if(!nrow(off)||any(!is.finite(off$corrected_offset_from_3))||any(!is.finite(off$corrected_offset_from_5)))stop("The original returned undefined corrected offsets. Check transcript orientation and anchor support.")
    if(anyNA(off$offset_from_5)||anyNA(off$offset_from_3))note("Some length classes lack a temporary offset. Source-corrected offsets are retained.")
    sites <- riboWaltz::psite_info(reads,off)
    after <- vapply(sites,nrow,integer(1))
    if(any(after<sizes))note(sprintf("Original psite_info removed %d footprints after offset estimation. Inspect corrected offsets near read ends.",sum(sizes-after)))
    if(any(after==0L))stop("A sample has no assignable positions after source near-end exclusions")
    frames <- riboWaltz::frame_psite_length(sites,ann,sample=names(sites),cl=100)$count_dt
    region <- riboWaltz::frame_psite(sites,ann,sample=names(sites),cl=100)$count_dt
    required(frames,c("sample","length","region","frame","count","scaled_count"),"frame table")
    required(region,c("sample","region","frame","count","scaled_count"),"regional frame table")
    if(any(!is.finite(frames$scaled_count))||any(!is.finite(region$scaled_count)))note("Undefined scaled frame counts are retained for regions or length classes with no contributing observations.")
    emit(off,"offsets.tsv");emit(rbindlist(sites,idcol="sample",use.names=TRUE,fill=TRUE),"sites.tsv");emit(frames,"frames.tsv");emit(region,"region-frames.tsv")
    emit(data.table(sample=names(sites),imported=unname(count),filtered=unname(sizes),sites=unname(after),riboWaltz=as.character(packageVersion("riboWaltz"))),"runtime.tsv")
    saveRDS(list(offsets=off,sites=sites,frames=frames,region_frames=region),file.path(out,"original.rds"))
}
fail <- function(e,code){message(conditionMessage(e));writeLines(paste(conditionMessage(e),"Inspect caller.log."),file.path(out,"diagnosis.txt"));code}
code <- tryCatch({withCallingHandlers(main(),warning=function(w){message("Original warning: ",conditionMessage(w));note(conditionMessage(w));invokeRestart("muffleWarning")});0L},
                 unavailable=function(e)fail(e,3L),error=function(e)fail(e,2L))
writeLines(notes,file.path(out,"warnings.txt"));quit(save="no",status=code)
