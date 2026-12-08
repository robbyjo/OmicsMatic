# Download-free replay after installation of the pinned riboWaltz 2.0 runtime.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(args[1L],mustWork=TRUE)
.libPaths(c(file.path(Sys.getenv("HOME"),".local/opt/omicsmatic/ribowaltz/2.0/R-library"),.libPaths()))
suppressPackageStartupMessages({library(riboWaltz);library(data.table)})
stopifnot(as.character(packageVersion("riboWaltz"))=="2.0")
setDTthreads(1)
data("reads_list",package="riboWaltz");data("mm81cdna",package="riboWaltz");data("psite_offset",package="riboWaltz")
input <- file.path(root,"input");dir.create(input,showWarnings=FALSE)
write_tsv <- function(x,path) fwrite(x,path,sep="\t",quote=FALSE,na="NA")
write_tsv(mm81cdna,file.path(input,"annotation.tsv"))
write_tsv(rbindlist(reads_list,idcol="sample"),file.path(input,"reads.tsv.gz"))
write_tsv(psite_offset,file.path(input,"deposited.tsv"))
# Two disjoint length bands from the same measured sample exercise multisample output alignment.
split <- list(short=copy(reads_list[[1]][length %in% 24:27]),long=copy(reads_list[[1]][length %in% 28:32]))
write_tsv(rbindlist(split,idcol="sample"),file.path(input,"bands.tsv.gz"))
for (name in c("mouse-default","mouse-flank9","mouse-periodic","mouse-deposited","mouse-bands")) {
    dest <- file.path(root,"direct",name);dir.create(dest,recursive=TRUE,showWarnings=FALSE)
    reads <- if (name=="mouse-bands") lapply(split,copy) else lapply(reads_list,copy)
    if (name=="mouse-periodic") reads <- length_filter(reads,length_filter_mode="periodicity",periodicity_threshold=50)
    offsets <- if (name=="mouse-deposited") copy(psite_offset) else
        psite(reads,flanking=if(name=="mouse-flank9")9L else 6L,txt=TRUE,txt_file=file.path(dest,"consensus.tsv"))
    write_tsv(offsets,file.path(dest,"offsets.tsv"))
    sites <- psite_info(reads,offsets)
    write_tsv(rbindlist(sites,idcol="sample"),file.path(dest,"sites.tsv.gz"))
    frames <- frame_psite_length(sites,mm81cdna,sample=names(sites),multisamples="independent",cl=100)$count_dt
    regions <- frame_psite(sites,mm81cdna,sample=names(sites),multisamples="independent",cl=100)$count_dt
    write_tsv(frames,file.path(dest,"frames.tsv"))
    write_tsv(regions,file.path(dest,"region-frames.tsv"))
}
