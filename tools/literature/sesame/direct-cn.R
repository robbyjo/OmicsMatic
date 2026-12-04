suppressPackageStartupMessages(library(sesame))
options(warn=1)
addr=get(load("MM285.address.rda"))
read.signal=function(sample){
 prefix=sub("_Grn.idat.gz$","",Sys.glob(paste0(sample,"*_Grn.idat.gz")))
 x=readIDATpair(prefix, platform="MM285", manifest=addr$ordering, controls=addr$controls)
 totalIntensities(x)
}
target=read.signal("GSM8471743")
g1=read.signal("GSM8471623"); g2=read.signal("GSM8472063")
annotation=get(load("MM285.probeInfo.rda"))$mapped.probes.mm10
genome=get(load("genomeInfo.mm10.rda"))
ids=intersect(names(annotation),names(target))
den=(g1[ids]+g2[ids])/2
ratio=rep(NA_real_,length(ids));names(ratio)=ids
keep=is.finite(target[ids]) & target[ids]>0 & is.finite(den) & den>0
ratio[keep]=log2(target[ids][keep]/den[keep])
coords=annotation[ids]
bins=sesame:::getBinCoordinates(genome$seqInfo,genome$gapInfo,coords)
values=sesame:::binSignals(ratio,bins,coords)
set.seed(1977)
segments=sesame:::segmentBins(values,bins)
saveRDS(list(probes=ratio,bins=bins,signals=values,segments=segments),"cn-reference.rds")
cat("probes",length(ratio),"usable",sum(keep),"bins",length(values),"segments",nrow(segments),"\n")
