# Run the original 2.0 source directly on transcript-coordinate BAMs.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) %in% 2:3, args[2] %in% c("figure","periodicity"))
root <- file.path(normalizePath(args[1]),"analysis")
mode <- args[2]
extremity <- if(length(args)==3) args[3] else "auto"
stopifnot(extremity %in% c("auto","5end","3end"))
suppressPackageStartupMessages(library(riboWaltz))
suppressPackageStartupMessages(library(data.table))
stopifnot(as.character(packageVersion("riboWaltz"))=="2.0")
setDTthreads(1L)
ann <- fread(file.path(root,"annotation.tsv"))
samples <- paste0("GSM819613",1:4)
reads <- setNames(lapply(samples,function(s){
    result <- bamtolist(file.path(root,s),ann,name_samples=setNames(s,"align"),
                        transcript_align=TRUE,indel_threshold=5); result[[1]]
}),samples)
d <- file.path(root,paste0("direct-",mode,if(extremity=="auto") "" else paste0("-",extremity)))
dir.create(d,showWarnings=FALSE)
if(mode=="figure") {
  selected <- length_filter(reads,length_filter_mode="custom",length_range=27:31,
                            txt=TRUE,txt_file=file.path(d,"length-filter.tsv"))
} else {
  selected <- length_filter(reads,length_filter_mode="periodicity",periodicity_threshold=50,
                            txt=TRUE,txt_file=file.path(d,"length-filter.tsv"))
}
off <- psite(selected,flanking=6,start=TRUE,extremity=extremity)
assigned <- psite_info(selected,off)
frames <- frame_psite_length(assigned,ann,sample=samples,cl=100)$count_dt
regions <- frame_psite(assigned,ann,sample=samples,cl=100)$count_dt
fwrite(off,file.path(d,"offsets.tsv"),sep="\t",na="NA")
fwrite(rbindlist(assigned,idcol="sample",use.names=TRUE),file.path(d,"sites.tsv"),sep="\t",na="NA")
fwrite(frames,file.path(d,"frames.tsv"),sep="\t",na="NA")
fwrite(regions,file.path(d,"region-frames.tsv"),sep="\t",na="NA")
