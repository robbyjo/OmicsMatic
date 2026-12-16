# Independent direct calculation for the balanced synthetic example in reference.R
a <- commandArgs(TRUE)
d <- read.delim(a[1],stringsAsFactors=FALSE)
id <- paste(pmin(d$SFE_1,d$SFE_2),pmax(d$SFE_1,d$SFE_2))
keep <- unique(id[d$arm %in% c("P","M") & d$nFDR2<=.25])
means <- tapply(d$wES,list(id,d$arm),mean)
hits <- tapply(d$nFDR2<=.25,list(id,d$arm),sum)
sig <- tapply(ifelse(d$nFDR2<=.25,d$wES,NA),list(id,d$arm),mean,na.rm=TRUE)
cut <- quantile(abs(means[keep,"null_M"]-means[keep,"null_P"]),.99)
dist <- sort(abs(sig[,"null_M"]-sig[,"null_P"])*sin(pi/4))
ncut <- dist[round(length(dist)*.99)]
z <- means[keep,"M"]-means[keep,"P"]
p <- hits[keep,"P"]
m <- hits[keep,"M"]
decide <- function(passed,maxother,switch){
  r <- rep("selected",length(passed))
  if(anyNA(passed))return(rep("NA",length(passed)))
  r[passed] <- "PM_enriched"
  r[passed & p>=6 & m<=maxother] <- "P_specific"
  r[passed & m>=6 & p<=maxother] <- "M_specific"
  if(switch) r[passed & m>=6 & p>=6 & means[keep,"M"]*means[keep,"P"]<0] <- "PM_switch"
  r
}
x <- data.frame(SFE_1=sub(" .*","",keep),SFE_2=sub(".* ","",keep),P_hits=p,M_hits=m,delta=z,
                category=decide(abs(z)>cut,1,FALSE),notebook_sensitivity=decide(abs(z)/sqrt(2)>ncut,2,TRUE))
write.table(x,file.path(a[2],"ref-summary.tsv"),sep="\t",quote=FALSE,row.names=FALSE)
