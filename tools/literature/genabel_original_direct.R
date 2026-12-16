# SPDX-License-Identifier: GPL-3.0-or-later
# Independent direct R calculation for the original software controls.
a <- commandArgs(TRUE)
.libPaths(c(a[1],.libPaths()))
suppressPackageStartupMessages(library(GenABEL))
options(digits=17)
ph <- read.delim(a[2],colClasses="character",check.names=FALSE,stringsAsFactors=FALSE,na.strings="NA")
rownames(ph) <- ph$id
ph$height <- as.numeric(ph$height);ph$age <- as.numeric(ph$age);ph$sex <- as.numeric(ph$sex)
if ("chip" %in% names(ph)) ph$chip <- factor(ph$chip)
k <- read.delim(a[3],colClasses="character",check.names=FALSE,stringsAsFactors=FALSE)
K <- as.matrix(k[,-1]); storage.mode(K) <- "double";rownames(K) <- k[[1]]
if (a[4]=="lower") K[upper.tri(K)] <- t(K)[upper.tri(K)]
K <- K[ph$id,ph$id,drop=FALSE]
cs <- if(a[5]=="none") character() else strsplit(a[5],",",fixed=TRUE)[[1]]
form <- if(length(cs)) reformulate(cs,response="height") else ph$height
fit <- if(a[6]=="estimated") GenABEL::polygenic(form,kinship.matrix=K,data=ph,trait.type="gaussian",quiet=TRUE) else
    GenABEL::polygenic(form,kinship.matrix=K,data=ph,trait.type="gaussian",fixh2=as.numeric(a[6]),quiet=TRUE)
saveRDS(fit,a[7])
