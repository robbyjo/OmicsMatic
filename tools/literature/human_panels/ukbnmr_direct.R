args <- commandArgs(TRUE)
root <- args[1]
library(ukbnmr)
stopifnot(as.character(packageVersion("ukbnmr"))=="2.2")
options(digits=17)
setwd(root)
# Encode NA and NaN separately. Standard CSV writers may collapse their spellings.
emit <- function(tab,path) {
  encode <- function(col) {
    if (!is.numeric(col)) return(as.character(col))
    vapply(col,function(x) {
      if (is.nan(x)) return("NaN")
      if (is.na(x)) return("NA")
      sprintf("%.17g",x)
    },character(1))
  }
  out <- as.data.frame(lapply(tab,encode),stringsAsFactors=FALSE,check.names=FALSE)
  write.table(out,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
public <- foreign::read.xport("refs/SSFA_C.xpt")
# Four n3, seven n6, six saturated and seven monounsaturated measured fatty acids.
n3 <- c("SSALN_N","SSEPA_N","SSDP3_N","SSDHA_N")
n6 <- c("SSLNA_N","SSGLA_N","SSHGL_N","SSED1_N","SSARA_N","SSDTA_N","SSDP6_N")
sfa <- c("SSMR1_N","SSPM1_N","SSST1_N","SSAR1_N","SSDA1_N","SSLG1_N")
mufa <- c("SSML1_N","SSPL1_N","SSOL1_N","SSVC1_N","SSEN1_N","SSDE1_N","SSNR1_N")
fa <- c(n3,n6,sfa,mufa)
stopifnot(length(unique(fa))==24,all(fa %in% names(public)))
agg <- function(set) rowSums(public[,set,drop=FALSE],na.rm=FALSE)/1000
u <- data.frame(profile=seq_len(nrow(public)),Omega_3=agg(n3),Omega_6=agg(n6),PUFA=agg(c(n3,n6)),
                SFA=agg(sfa),MUFA=agg(mufa),Total_FA=agg(fa),LA=public$SSLNA_N/1000,DHA=public$SSDHA_N/1000)
emit(u,"nhanes.tsv")
example <- ukbnmr::extract_biomarkers(ukbnmr::test_data)
emit(example, "upstream-example.tsv")
edge <- data.frame(profile=letters[1:10],Omega_3=c(1,-1,0,NA,NaN,Inf,1,0,1,NA),PUFA=c(0,0,0,NaN,NA,Inf,Inf,-2,NA,2),
                   Omega_3_pct_PUFA=999,Total_FC_by_CE=111,DHA_pct=999)
emit(edge, "edges.tsv")
for (key in c("showcase","nhanes","upstream-example","edges")) {
  inp <- read.delim(paste0(key,".tsv"),sep="\t",na.strings="NA",stringsAsFactors=FALSE,check.names=FALSE)
  res <- ukbnmr::compute_extended_ratios(inp)
  emit(res,paste0(key,"-stock.tsv"))
  cat(key,nrow(inp),ncol(inp),ncol(res),"\n")
}
