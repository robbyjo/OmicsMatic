# Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later
# Complete scalar-grid reference from the actually loaded, unmodified minfi namespace.
args <- commandArgs(TRUE)
stopifnot(length(args) == 1L, !dir.exists(args[[1]]))
out <- args[[1]]; dir.create(out)
suppressPackageStartupMessages(library(minfi))
stopifnot(as.character(packageVersion("minfi")) == "1.58.0")
ns <- asNamespace("minfi")
sourceWarnings <- integer()
observe <- function(expr) withCallingHandlers(expr, warning=function(w) {
    key <- conditionMessage(w)
    if (!key %in% names(sourceWarnings)) sourceWarnings[[key]] <<- 0L
    sourceWarnings[[key]] <<- sourceWarnings[[key]] + 1L
    invokeRestart("muffleWarning")
})
fmt <- function(x) {
    stopifnot(length(x) == 1L)
    if (is.nan(x)) return("NaN")
    if (is.na(x)) return("NA")
    if (is.infinite(x)) return(if(x > 0) "Inf" else "-Inf")
    if (x == 0) return(if (1/x < 0) "-0" else "0")
    sprintf("%.17g", x)
}
tokens <- c("NA", "NaN", "-Inf", "-10", "-0", "0", "2.2250738585072014e-308", "1e-300", "1", "2", "1e300", "Inf")
offsets <- c("0", "100", "1e308", "Inf")
thresholds <- c("0", "0.1", "0.5")
rows <- list(); i <- 0L
for (m in tokens) for (u in tokens) for (offset in offsets) for (threshold in thresholds) for (minZero in c(TRUE,FALSE)) {
    mm <- matrix(as.numeric(m),1,1); uu <- matrix(as.numeric(u),1,1)
    object <- MethylSet(Meth=mm,Unmeth=uu)
    beta <- observe(get(".betaFromMethUnmeth",ns)(mm,uu,offset=as.numeric(offset),betaThreshold=as.numeric(threshold),minZero=minZero))
    rawM <- observe(getM(object))
    fromBeta <- observe(logit2(beta))
    cn <- observe(getCN(object))
    if (minZero) {
        stopifnot(identical(beta,observe(getBeta(object,offset=as.numeric(offset),betaThreshold=as.numeric(threshold)))))
        stopifnot(identical(fromBeta,observe(getM(object,type="beta",offset=as.numeric(offset),betaThreshold=as.numeric(threshold)))))
    }
    i <- i+1L
    rows[[i]] <- c(m,u,offset,threshold,tolower(as.character(minZero)),fmt(beta),fmt(rawM),fmt(fromBeta),fmt(cn))
}
write.table(do.call(rbind,rows),file.path(out,"methylset.tsv"),quote=FALSE,sep="\t",row.names=FALSE,
    col.names=c("methylated","unmethylated","offset","threshold","minimum_zero","beta","m_raw","m_beta","copy_number"))

rows <- list(); i <- 0L
for (token in c(tokens,"-1024","1023","1024")) {
    x <- as.numeric(token)
    i <- i+1L;rows[[i]] <- c(token,fmt(observe(logit2(x))),fmt(observe(ilogit2(x))))
}
write.table(do.call(rbind,rows),file.path(out,"ratio-transforms.tsv"),quote=FALSE,sep="\t",row.names=FALSE,
    col.names=c("value","logit2","ilogit2"))

rows <- list(); i <- 0L
for (betaToken in c("ABSENT",tokens)) for (mToken in c("ABSENT",tokens)) {
    if (betaToken=="ABSENT" && mToken=="ABSENT") next
    object <- RatioSet(Beta=if(betaToken=="ABSENT")NULL else matrix(as.numeric(betaToken),1,1),
                       M=if(mToken=="ABSENT")NULL else matrix(as.numeric(mToken),1,1))
    i<-i+1L;rows[[i]]<-c(betaToken,mToken,fmt(observe(getBeta(object))),fmt(observe(getM(object))))
}
write.table(do.call(rbind,rows),file.path(out,"ratio-assays.tsv"),quote=FALSE,sep="\t",row.names=FALSE,
    col.names=c("stored_beta","stored_m","beta","m"))

# The complete original method computes its own control summaries. Export those
# summaries too: the Java scalar function consumes them and does not claim an
# independent median/MAD implementation or raw-IDAT decoding.
rows <- list(); i <- 0L
for (controlCase in c("variable","constant","missing")) for (probeToken in tokens) {
    red <- matrix(c(if(controlCase=="constant") rep(3,5) else if(controlCase=="missing")c(NA,2,4,7,9) else c(1,2,4,7,9),
                    as.numeric(probeToken),2,as.numeric(probeToken),4,as.numeric(probeToken)),10,1)
    green <- matrix(c(if(controlCase=="constant")rep(5,5) else c(2,4,6,8,10),
                      3,4,as.numeric(probeToken),5,as.numeric(probeToken)),10,1)
    rownames(red)<-rownames(green)<-as.character(seq_len(10));colnames(red)<-colnames(green)<-"sample"
    tr<-data.frame(Name="red",AddressA=6L,AddressB=7L)
    tg<-data.frame(Name="green",AddressA=8L,AddressB=9L)
    t2<-data.frame(Name="both",AddressA=10L)
    p <- observe(get(".detectionP",ns)(red,green,c("red","green","both"),seq_len(5),tr,tg,t2))
    rMu<-DelayedMatrixStats::colMedians(red[1:5,,drop=FALSE]);rSd<-DelayedMatrixStats::colMads(red[1:5,,drop=FALSE])
    gMu<-DelayedMatrixStats::colMedians(green[1:5,,drop=FALSE]);gSd<-DelayedMatrixStats::colMads(green[1:5,,drop=FALSE])
    for (kind in c("TYPE_I_RED","TYPE_I_GREEN","TYPE_II")) {
        indices<-switch(kind,TYPE_I_RED=c(6,7,6,7),TYPE_I_GREEN=c(8,9,8,9),TYPE_II=c(10,10,10,10))
        i<-i+1L;rows[[i]]<-c(controlCase,kind,fmt(red[indices[1],1]),fmt(red[indices[2],1]),
            fmt(green[indices[3],1]),fmt(green[indices[4],1]),fmt(rMu),fmt(rSd),fmt(gMu),fmt(gSd),
            fmt(p[switch(kind,TYPE_I_RED="red",TYPE_I_GREEN="green",TYPE_II="both"),1]))
    }
}
write.table(do.call(rbind,rows),file.path(out,"detection.tsv"),quote=FALSE,sep="\t",row.names=FALSE,
    col.names=c("controls","probe_type","red_a","red_b","green_a","green_b","red_median","red_mad","green_median","green_mad","p"))
functions <- c(".betaFromMethUnmeth","logit2","ilogit2")
writeLines(unlist(lapply(functions,function(name)c(name,deparse(get(name,ns),width.cutoff=500L)))),file.path(out,"loaded-functions.R.txt"))
report <- list(status="PASS_COMPLETE_ORIGINAL_MINFI158_SCALAR_AND_DETECTION_REFERENCE_GRID",minfi=as.character(packageVersion("minfi")),R=as.character(getRversion()),
    methylset_rows=length(tokens)^2*length(offsets)*length(thresholds)*2L,ratio_transform_rows=length(tokens)+3L,ratio_assay_rows=(length(tokens)+1L)^2-1L,
    detection_rows=3L*length(tokens)*3L,source_warnings=as.list(sourceWarnings),raw_IDATs_decoded=FALSE,array_normalization_executed=FALSE,
    original140_namespace_loaded=FALSE,whole_minfi_admitted=FALSE,whole_goal_complete=FALSE)
jsonlite::write_json(report,file.path(out,"REPORT.json"),pretty=TRUE,auto_unbox=TRUE,na="string")
writeLines(capture.output(sessionInfo()),file.path(out,"SESSION-INFO.txt"))
cat("PASS_COMPLETE_ORIGINAL_MINFI158_SCALAR_AND_DETECTION_REFERENCE_GRID\n")
