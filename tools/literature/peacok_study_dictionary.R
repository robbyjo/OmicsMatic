#!/usr/bin/env Rscript
# Read the original Excel cells independently of the Python OOXML exporter.
suppressPackageStartupMessages(library(readxl))
a <- commandArgs(trailingOnly=TRUE)
if (length(a)!=2L) stop("Supply the R041 workbook and a packaged phenotypes.tsv")
book <- as.data.frame(read_excel(a[1],sheet="S1_phenotypes",col_types="text",trim_ws=FALSE,na=character(0)))
book <- book[!is.na(book$phenotype),]
observed <- read.delim(a[2],colClasses="character",na.strings=character(0),check.names=FALSE)
fields <- c("phenotype","type","plain_english_name","cases_count","controls_count","grp","ctgy","icd10_chapter")
for (field in fields) {
    original <- book[[field]]
    original[is.na(original)] <- ""
    stopifnot(identical(original,observed[[field]]))
}
cat(nrow(observed), length(fields), nrow(observed)*length(fields), as.character(packageVersion("readxl")), "\n")
