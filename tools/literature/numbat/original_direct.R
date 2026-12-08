# Independent direct invocation of the original package on a measured thyroid tumor.
a <- commandArgs(trailingOnly=TRUE)
stopifnot(length(a)>=5)
suppressPackageStartupMessages(library(numbat))
stopifnot(as.character(packageVersion("numbat"))=="1.4.2")
set.seed(117)
cores <- if (length(a)<8) 1L else as.integer(a[8])
outcome <- numbat::run_numbat(readRDS(a[1]),readRDS(a[2]),readRDS(a[3]),out_dir=a[4],genome="hg38",
    max_iter=as.integer(a[5]),ncores=cores,ncores_nni=cores,plot=length(a)<6 || a[6]=="true",
    min_LLR=if (length(a)<7) 5 else as.numeric(a[7]))
writeLines(as.character(outcome),file.path(a[4],"direct-outcome.txt"))
