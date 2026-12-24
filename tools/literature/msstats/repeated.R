# SPDX-License-Identifier: GPL-3.0-or-later
# Original MSstats comparison on generated protein-level summaries and
# the package's public standard. No licensed search software is involved.
args <- commandArgs(TRUE)
stopifnot(length(args)==1L, dir.create(args[1]))
suppressPackageStartupMessages(library(MSstats))
stopifnot(packageVersion("MSstats")=="4.8.7",packageVersion("MSstatsConvert")=="1.10.5")
data.table::setDTthreads(1)
options(digits=17,scipen=40)
saveTable <- function(tab,path) {
  tab <- as.data.frame(tab)
  for (j in seq_along(tab)) if (is.numeric(tab[[j]])) {
    x <- tab[[j]]
    tab[[j]] <- ifelse(is.na(x),"NA",sprintf("%.17g",x))
  }
  write.table(tab,path,sep="\t",quote=FALSE,row.names=FALSE,na="NA")
}
run <- function(name,tab,weights) {
  dest <- file.path(args[1],name)
  stopifnot(dir.create(dest))
  put <- function(x,k) saveTable(x,file.path(dest,paste0(k,".tsv")))
  put(tab,"runs")
  put(data.frame(Label=rownames(weights),weights,check.names=FALSE),"contrasts")
  data <- list(ProteinLevelData=tab,FeatureLevelData=data.frame(LABEL=factor("L"),Label="L"))
  ans <- groupComparison(weights,data,save_fitted_models=TRUE,use_log_file=FALSE,verbose=FALSE)
  put(ans$ComparisonResult,"expected")
  fits <- ans$FittedModel
  desc <- lapply(fits,function(f) {
    if (is.null(f)) return(c("none",NA,NA,NA))
    if (inherits(f,"lm")) return(c("fixed",NA,NA,sigma(f)^2))
    v <- as.data.frame(lme4::VarCorr(f))
    x <- v$vcov[grepl(":",v$grp)]
    c(if (length(x)) "subject+condition:subject" else "subject",
      v$vcov[v$grp=="SUBJECT"],if (length(x)) x else NA,sigma(f)^2)
  })
  m <- data.frame(Protein=sort(unique(tab$Protein)),do.call(rbind,desc))
  names(m) <- c("Protein","Model","SubjectVariance","ConditionSubjectVariance","ResidualVariance")
  put(m,"models")
}

set.seed(724032)
make <- function(independent=FALSE,tech=2L) {
  t <- expand.grid(injection=seq_len(tech),i=1:7,GROUP=LETTERS[1:3],stringsAsFactors=FALSE)
  t$SUBJECT <- paste0(if (independent) t$GROUP else "S",t$i)
  t$RUN <- paste0("run",seq_len(nrow(t)))
  t$originalRUN <- t$RUN
  t$more50missing <- FALSE
  t$NumMeasuredFeature <- 8L
  t$NumImputedFeature <- 1L
  t$TotalGroupMeasurements <- 7L*tech*10L
  t
}
protein <- function(t,id,a=1,b=.55) {
  t$Protein <- id
  u <- as.integer(factor(t$SUBJECT))
  v <- as.integer(interaction(t$GROUP,t$SUBJECT,drop=TRUE))
  t$LogIntensities <- 22+c(0,.3,-.4)[match(t$GROUP,LETTERS)] +
     a*rnorm(max(u))[u]+b*rnorm(max(v))[v]+rnorm(nrow(t),sd=.38)
  t
}
W <- rbind(B_A=c(-1,1,0),C_A=c(-1,0,1),C_B=c(0,-1,1),BC_A=c(-1,.5,.5))
colnames(W) <- LETTERS[1:3]
for (i in 1:3) {
  t <- make(i==2L,if(i==1L) 1L else 2L)
  rows <- lapply(1:9,function(j) protein(t,paste0("p0",j),if(j==2) 0 else 1,if(j==3) 0 else .55))
  rows[[4]]$LogIntensities[c(1,3,9)] <- NA
  rows[[5]]$LogIntensities[t$GROUP=="C"] <- NA
  rows[[6]]$LogIntensities[t$GROUP!="C"] <- NA
  rows[[7]]$LogIntensities[t$i!=1] <- NA
  rows[[8]]$LogIntensities[t$i%%3!=match(t$GROUP,LETTERS)-1] <- NA
  rows[[9]]$LogIntensities[t$i==1 & t$GROUP=="C"] <- NA
  run(c("paired","nested","crossed")[i],do.call(rbind,rows),W)
}
# Original public reference. Reassigning injection indices as subjects
# in a separate control exercises blocking without claiming biological pairing.
data("DDARawData",package="MSstats")
set.seed(1)
std <- dataProcess(DDARawData,normalization=FALSE,use_log_file=FALSE,verbose=FALSE)
tab <- as.data.frame(std$ProteinLevelData)
stopifnot(length(unique(tab$Protein))==6L,length(unique(tab$RUN))==18L,
          anyDuplicated(tab[c("Protein","RUN")])==0L)
weights <- rbind(C2_C1=c(-1,1,0,0,0,0),C4_C3=c(0,0,-1,1,0,0),C6_C5=c(0,0,0,0,-1,1))
colnames(weights) <- paste0("C",1:6)
run("standard",tab,weights)
tab$SUBJECT <- paste0("injection",1+(as.integer(as.character(tab$RUN))-1)%%3)
run("blocked",tab,weights)
writeLines(c(R.version.string,paste("MSstats",packageVersion("MSstats")),
             paste("lme4",packageVersion("lme4")),paste("MSstatsConvert",packageVersion("MSstatsConvert"))),
           file.path(args[1],"versions.txt"))
