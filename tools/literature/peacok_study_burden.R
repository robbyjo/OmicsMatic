#!/usr/bin/env Rscript
# Re-evaluate the authors' unchanged table-selection expressions on their deposited aggregate data.
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly=TRUE)
if (length(args)!=2L) stop("Use refs output-directory")
refs <- args[1]; out <- args[2]; dir.create(out,recursive=TRUE,showWarnings=FALSE)
# Only evaluate selections from the two checked upstream files.
check <- function(name, expected) {
  file <- file.path(refs, name)
  stopifnot(file.exists(file))
  text <- system2("sha256sum", c("--", shQuote(file)), stdout=TRUE)
  stopifnot(length(text)==1L, identical(substr(text,1,64), expected))
}
check("collapsing_analysis.Rmd", "21708823abb174a206e4eb57ce81200272adb75db5a5391f80688d2894bd7601")
check("figure2.R", "47e2e44f072e3ff18d20220cdfdc781dc6f67f3e086989aa3c0873e406359e2a")
matches <- function(file,pat) {
    lines <- readLines(file.path(refs,file),warn=FALSE)
    lines[grep(pat,lines)]
}
X <- fread(file.path(refs,"ST10 Collapsing.tsv"))
setnames(X,c("Gene","Phenotype","Model","P","Number of Carriers","Beta","Beta Lower","Beta Upper","Somatic"),
           c("geno","pheno","model","p","nCases","beta","lower","upper","somatic"))
FINAL <- X[p<=1e-8 & model!="ptv5pcnt"]
cmd <- matches("collapsing_analysis.Rmd","^BEST <- FINAL")
stopifnot(length(cmd)==1L);eval(parse(text=cmd))
fwrite(BEST[,.(gene=geno,phenotype=pheno,model,p,carriers=nCases,beta,lower,upper,somatic)],
       file.path(out,"released-best.tsv"),sep="\t")
COLLAPSING <- copy(BEST)
fig <- readLines(file.path(refs,"figure2.R"),warn=FALSE)
start <- grep("^COLLAPSING %<>%",fig); stop <- grep("^plot <- rbind",fig)
stopifnot(length(start)==1L,length(stop)==1L,start<stop)
suppressPackageStartupMessages(library(magrittr))
eval(parse(text=fig[start:stop]))
exclude <- matches("figure2.R","^B <- ggplot")
stopifnot(length(exclude)==1L,grepl("plot\\[geno!='HBB',\\]",exclude))
plotted <- plot[geno!='HBB'][order(beta)]
fwrite(plotted[,.(gene=geno,phenotype=pheno,model,p,carriers=nCases,beta,lower,upper,somatic)],
       file.path(out,"figure2-reconstruction.tsv"),sep="\t")
