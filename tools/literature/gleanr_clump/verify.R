# SPDX-License-Identifier: GPL-3.0-or-later
# Run the pinned authors' calculations with fixture-local paths and installed packages.
args.in <- commandArgs(trailingOnly=TRUE)
ref <- function(f) file.path(args.in[1],f)
library(data.table)
library(dplyr)
library(magrittr)
options(digits=15)
# Only adapt the hard-coded I/O and package loading. Retain the selection code.
run.author <- function(name,paths) {
    code <- readLines(ref(name),warn=FALSE)
    code <- code[!grepl("^(setwd\\(|pacman::p_load)",code)]
    for (key in names(paths)) {
        stopifnot(any(grepl(key,code,fixed=TRUE)))
        code <- gsub(key,paths[[key]],code,fixed=TRUE)
    }
    e <- new.env(parent=globalenv())
    e$commandArgs <- function(...)args.in[-1]
    eval(parse(text=code),envir=e)
}
qcpath <- "/data/abattle4/lab_data/GWAS_summary_statistics/PanUKBB/"
hq <- paste0(qcpath,"high_quality_common_variants_EUR.txt.bgz")
if (args.in[2]=="leads.txt") {
    run.author("post.R",setNames("quality.csv",hq))
} else {
    run.author("qc.R",setNames(c("qc.tsv","quality.csv"),paste0(qcpath,
        c("full_variant_qc_metrics.txt.bgz","high_quality_common_variants_EUR.txt.gz"))))
    run.author("pre.R",setNames(c("quality.csv","hm.tsv","reference.txt"),c(hq,
        "/data/abattle4/aomdahl1/reference_data/hapmap_chr_ids.txt",
        "/scratch16/abattle4/ashton/snp_networks/reference_files/thouG_reference_snps.txt")))
}
