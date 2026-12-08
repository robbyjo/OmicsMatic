# Direct source comparisons on three independent, measured footprints.
args=commandArgs(trailingOnly=TRUE);root=normalizePath(args[1]);setwd(root)
suppressPackageStartupMessages({library(riboWaltz);library(data.table);library(ggplot2)})
stopifnot(as.character(packageVersion("riboWaltz"))=="2.0")
historical=new.env(parent=.GlobalEnv);sys.source("refs/old-psites.R",envir=historical)
jobs=expand.grid(sample=c("mcf7","mouse1","mouse2"),flanking=c(6L,9L),stringsAsFactors=FALSE)
for(i in seq_len(nrow(jobs))){
  sample=jobs$sample[i];flank=jobs$flanking[i];species=if(sample=="mcf7")"human"else"mouse"
  dest=file.path("original",paste0(sample,"-f",flank));dir.create(dest,recursive=TRUE,showWarnings=FALSE)
  a=fread(file.path("mapping",species,"annotation.tsv"))
  reads=fread(cmd=paste("gzip -dc",shQuote(file.path("mapping",sample,"fragments.tsv.gz"))))
  reads[,sample:=NULL];data=setNames(list(reads),sample)
  mode=capture.output(off<-psite(copy(data),flanking=flank))
  writeLines(mode,file.path(dest,"source-mode.txt"))
  sites=psite_info(copy(data),copy(off))
  f=frame_psite_length(copy(sites),a,sample,cl=100)$count_dt
  reg=frame_psite(copy(sites),a,sample,cl=100)$count_dt
  fwrite(off,file.path(dest,"offsets.tsv"),sep="\t",na="NA")
  dt=copy(sites[[sample]]);dt[,sample:=rep(sample,.N)]
  fwrite(dt,file.path(dest,"sites.tsv.gz"),sep="\t",na="NA")
  fwrite(f,file.path(dest,"frames.tsv"),sep="\t",na="NA")
  fwrite(reg,file.path(dest,"region-frames.tsv"),sep="\t",na="NA")
  old=copy(reads);setnames(old,c("cds_start","cds_stop"),c("start_pos","stop_pos"))
  h=tryCatch(historical$psite(setNames(list(old),sample),flanking=flank),error=function(e)e)
  if(inherits(h,"error")){
      writeLines(conditionMessage(h),file.path(dest,"historical-diagnostic.txt"))
  }else{
      fwrite(h,file.path(dest,"historical-offsets.tsv"),sep="\t",na="NA")
  }
}
