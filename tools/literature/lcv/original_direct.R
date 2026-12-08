# Independently invoke the original two-script interface on already harmonized real summary statistics.
a <- commandArgs(trailingOnly=TRUE)
src <- normalizePath(a[1]);input <- normalizePath(a[2]);out <- a[3];mode <- a[4]
dir.create(out,recursive=TRUE)
out <- normalizePath(out)
d <- read.delim(input, colClasses=c(SNP="character"),check.names=FALSE)
setwd(src)
source("RunLCV.R")
opts <- switch(mode,
    default=list(), weighted=list(no.blocks=41,weights=d$WEIGHT,sig.threshold=30),
    fixed=list(no.blocks=27,ldsc.intercept=0,crosstrait.intercept=0,n.1=1,n.2=1,intercept.12=-.05),
    cross=list(no.blocks=31,crosstrait.intercept=0,intercept.12=0),
    stop("invalid mode"))
fit <- do.call(RunLCV,c(list(ell=d$L2,z.1=d$Z1,z.2=d$Z2),opts))
saveRDS(fit,file.path(out,"original.rds"))
writeLines(paste(names(unlist(fit)),sprintf("%.17g",unlist(fit)),sep="\t"),file.path(out,"expected.tsv"))
