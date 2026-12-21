#!/usr/bin/env Rscript
# SPDX-License-Identifier: GPL-3.0-or-later
# Recompute controls with the original shaPRS 1.21 source. No private samples.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L, packageVersion("qvalue") == "2.44.0")
refs <- normalizePath(args[1], mustWork=TRUE)
stopifnot(dir.create(args[2]))
setwd(args[2])
Sys.setlocale("LC_COLLATE", "C")
library(Matrix)
library(compiler)
source(file.path(refs,"shaPRS.R"))
stopifnot(read.dcf(file.path(refs, "DESCRIPTION"))[1,"Version"]=="1.21")
write_tab <- function(x, path) write.table(x, path, row.names=FALSE, quote=FALSE, sep="\t")
original <- function(key, a, b, rho=0, discard=TRUE, retain=TRUE) {
    stopifnot(dir.create(key))
    pa <- file.path(key,"a")
    pb <- file.path(key,"b")
    write_tab(a, pa)
    write_tab(b, pb)
    shaPRS(pa,pb,file.path(key,"expected"),rho,discard,retain)
}
toy <- function(key) read.table(file.path(refs,key),header=TRUE)
a <- toy("phenoA_sumstats")
b <- toy("phenoB_sumstats")
original("toy",a,b)
original("missing",a,toy("phenoB_sumstats_missing"))
original("common",a,toy("phenoB_sumstats_missing"),0,TRUE,FALSE)

# Public effects and standard errors, with controlled N, frequencies and input P.
s <- toy("pop_adjustinput")
stopifnot(nrow(s)==2200, length(unique(s$CHR))==22)
stats <- function(x,y,b,se,n) data.frame(chr=s$CHR, pos=s$BP, SNP=s$SNP,
    A1=x, A2=y, Freq1.Hapmap=.31, b=b, se=se, p=2*pnorm(-abs(b/se)), N=n)
a <- stats(s$A1.x,s$A2.x,s$Beta_A,s$SE_A,14174)
b <- stats(s$A1.y,s$A2.y,s$Beta_B,s$SE_B,12812)
original("large",a,b)
original("overlap",a,b,.2418)
original("reverse",b,a,.2418)

# Exercise all four allele orientations, ambiguity, mismatch and unavailable SNPs.
j <- seq_len(nrow(b))
swap <- j%%4 %in% c(1,3)
comp <- j%%4 %in% c(2,3)
changed <- b
changed[swap,c("A1","A2")] <- b[swap,c("A2","A1")]
changed$b[swap] <- -b$b[swap]
for (k in c("A1","A2")) changed[comp,k] <- chartr("ACGT","TGCA",changed[comp,k])
original("orient",a,changed[nrow(b):1,])
a2 <- a
a2[1,c("A1","A2")] <- c("A","T")
changed[1,c("A1","A2")] <- c("T","A")
changed[2,c("A1","A2")] <- if (a$A1[2] == "A") c("C","T") else c("A","C")
original("mixed",a2,changed[-3,])
original("same_strand",a2,changed[-3,],0,FALSE,FALSE)

# Use an actual signed LDRefBlend computation with nonzero and reversed entries.
weights <- read.table("orient/expected_SNP_lFDR",header=TRUE)
idx <- head(order(weights$lFDR),20)
ix <- match(weights$SNP[idx],s$SNP)
block <- s[ix,]
block$A1.y <- ifelse(swap[ix],block$A2.x,block$A1.x)
block$lFDR <- weights$lFDR[idx]
stopifnot(any(swap[ix]), any(!swap[ix]), any(block$lFDR>0 & block$lFDR<1))
mat <- function(z) outer(seq_len(20),seq_len(20), function(i,j) z^abs(i-j))
ld_a <- mat(.7)
ld_b <- mat(-.55)
ld <- LDRefBlend(Matrix(ld_a,sparse=TRUE),Matrix(ld_b,sparse=TRUE),block)
write_ld <- function(x, name) {
    colnames(x) <- block$SNP
    write_tab(data.frame(SNP=block$SNP,as.matrix(x),check.names=FALSE),name)
}
write_ld(ld_a,"ld-a")
write_ld(ld_b,"ld-b")
write_ld(ld,"expected-ld")
write_tab(data.frame(rho=shaPRS_rho(10308,5400,10308,4647,10308)),"expected-rho")

# Synthetic QC controls follow the AJHG script's chromosome selection and pooled refit.
# The first few nulls per chromosome guarantee support near the top of the lambda grid.
i <- rep(1:180,3)
ac <- data.frame(chr=rep(1:3,each=180),pos=i,SNP=paste0("s",seq_along(i)),A1="A",A2="G",
                 Freq1.Hapmap=.3,b=.02*cos(i),se=.03,p=.5,N=14174,INFO=.8,AF=.31)
bc <- ac
bc$N <- 12812
bc$se <- .032
bc$b <- ac$b + ifelse(i<=15, 0, ifelse(i%%5==0,.15,.036*sin(i*1.731)))
ac$INFO[i==20] <- .799
bc$AF[i==21] <- .0001
bc$se[i==22] <- .5
ac$se[i==23] <- .01
hm <- ac$SNP[i%%3==0]
write_tab(ac,"ibd-a")
write_tab(bc,"ibd-b")
writeLines(hm,"hm")
filter_pass <- function(tab) {
    g <- sqrt(2*tab$AF*(1-tab$AF))
    ss <- 2/sqrt(tab$N*tab$se^2)
    tab$INFO>=.8 & !(ss < .5*g | ss > g+.1 | ss < .1 | g<.05)
}
ok <- filter_pass(ac) & filter_pass(bc)
keep <- c()
for (chr in 1:3) {
    hit <- ok & ac$chr == chr
    key <- paste0("screen",chr)
    original(key,ac[hit,1:10],bc[hit,1:10],.2418)
    z <- read.table(file.path(key,"expected_SNP_lFDR"),header=TRUE)
    keep <- c(keep,z$SNP[z$lFDR<1 | z$SNP %in% hm])
}
stopifnot(length(keep)<sum(ok), any(!keep %in% hm))
original("ibd",ac[ac$SNP %in% keep,1:10],bc[bc$SNP %in% keep,1:10],.2418)
cat("Selected",length(keep),"of",sum(ok),"QC-passing variants\n")
