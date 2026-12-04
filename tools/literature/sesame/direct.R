suppressPackageStartupMessages(library(sesame))
stopifnot(as.character(packageVersion("sesame"))=="1.12.9",as.character(packageVersion("sesameData"))=="1.12.0")
map=sesameData::sesameDataList()
for(n in c("MM285.address","MM285.probeInfo","idatSignature","probeIDSignature","genomeInfo.mm10")) {
 e=new.env(parent=emptyenv());obj=load(paste0(n,".rda"),e)
 stopifnot(identical(obj,n))
 assign(map$EHID[match(n,map$Title)], e[[n]], envir=sesameData:::cacheEnv)
}
stopifnot(dir.create("original"))
prefixes=sub("_Grn.idat.gz$","",Sys.glob("GSM*_Grn.idat.gz"))
for(prefix in prefixes) {
 id=strsplit(prefix,"_",fixed=TRUE)[[1]][1]
 sdf=sesame::readIDATpair(prefix);qc=sesame::sesameQC(sdf);betas=sesame::openSesame(prefix)
 saveRDS(qc,file.path("original",paste0(id,".qc.rds")));saveRDS(betas,file.path("original",paste0(id,".beta.rds")))
 cat(id, length(betas),sum(is.na(betas)),qc$num_na,qc$num_nondt,qc$mean_intensity,"\n")
}
