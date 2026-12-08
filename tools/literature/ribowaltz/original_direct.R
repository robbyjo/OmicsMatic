# Direct calls to the unmodified release, with tabular outputs for independent comparison.
a <- commandArgs(TRUE);root <- normalizePath(a[1]);dir.create(file.path(root,"inputs"),showWarnings=FALSE)
.libPaths(c(file.path(Sys.getenv("HOME"),".local/opt/omicsmatic/ribowaltz/2.0/R-library"),.libPaths()))
library(riboWaltz); library(data.table);setDTthreads(1);stopifnot(as.character(packageVersion("riboWaltz"))=="2.0")
data("reads_list",package="riboWaltz");data("mm81cdna",package="riboWaltz");data("psite_offset",package="riboWaltz")
ann <- copy(mm81cdna);reads <- lapply(reads_list,copy)
emit <- function(x,path)fwrite(x,path,sep="\t",na="NA",quote=FALSE)
combined <- function(x)rbindlist(x,idcol="sample",use.names=TRUE,fill=TRUE)
if(!file.exists(file.path(root,"inputs/mouse-reads.tsv.gz")))emit(combined(reads),file.path(root,"inputs/mouse-reads.tsv.gz"))
if(!file.exists(file.path(root,"inputs/mouse-annotation.tsv")))emit(ann,file.path(root,"inputs/mouse-annotation.tsv"))
if(!file.exists(file.path(root,"inputs/deposited-offsets.tsv")))emit(psite_offset,file.path(root,"inputs/deposited-offsets.tsv"))
if(length(a)<2)quit("no",status=0)
name <- a[2];out <- file.path(root,"direct",name);dir.create(out,recursive=TRUE,showWarnings=FALSE)
if(startsWith(name,"yeast")){
  ann <- fread(file.path(root,"inputs/yeast-annotation.tsv"))
  if(grepl("gtf",name))ann<-riboWaltz::create_annotation(gtfpath=file.path(root,"inputs/yeast-transcripts.gtf"))
  reads <- bamtolist(file.path(root,"inputs/yeast-bam"),ann)
} else if(name=="mouse-bam"){
  reads <- bamtolist(file.path(root,"inputs/mouse-bam"),ann)
} else if(name=="mouse-split"){
  reads <- split(reads[[1L]],factor(rep(c("odd","even"),length.out=nrow(reads[[1L]])),levels=c("odd","even")))
}
if(grepl("periodic",name))reads <- length_filter(reads,length_filter_mode="periodicity",periodicity_threshold=50)
if(grepl("custom",name))reads <- length_filter(reads,length_filter_mode="custom",length_range=27:30)
ext <- if(grepl("5end",name))"5end" else if(grepl("3end",name))"3end" else "auto"
off <- psite(reads,start=!grepl("stop",name),flanking=6,extremity=ext,txt=TRUE,txt_file=file.path(out,"best-offset.tsv"))
sites <- psite_info(reads,off)
frames <- frame_psite_length(sites,ann,sample=names(sites),cl=100)$count_dt
region <- frame_psite(sites,ann,sample=names(sites),cl=100)$count_dt
emit(off,file.path(out,"offsets.tsv"));emit(combined(sites),file.path(out,"sites.tsv"))
emit(frames,file.path(out,"frames.tsv"));emit(region,file.path(out,"region-frames.tsv"))
emit(combined(reads),file.path(out,"reads.tsv.gz"))
saveRDS(list(offsets=off,sites=sites,frames=frames,region_frames=region),file.path(out,"original.rds"))
